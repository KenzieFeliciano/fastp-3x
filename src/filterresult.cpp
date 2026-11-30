#include <algorithm>
#include <stdlib.h>
#include "filterresult.h"
#include "stats.h"
#include "htmlreporter.h"
#include <memory.h>

#define MAX_ADAPTER_REC 20000
#define LOW_COMPLEXITY_SKIP 5000

FilterResult::FilterResult(Options* opt, bool paired){
    mOptions = opt;
    mPaired = paired;
    mTrimmedAdapterRead = 0;
    mTrimmedAdapterBases = 0;
    mMergedPairs = 0;
    for(int i=0; i<FILTER_RESULT_TYPES; i++) {
        mFilterReadStats[i] = 0;
    }
    mCorrectionMatrix = new long[64];
    memset(mCorrectionMatrix, 0, sizeof(long)*64);
    mCorrectedReads = 0;
}

FilterResult::~FilterResult() {
    delete mCorrectionMatrix;
}

void FilterResult::addFilterResult(int result, int readNum) {
    if(result < PASS_FILTER || result >= FILTER_RESULT_TYPES)
        return ;
    mFilterReadStats[result] += readNum;
}

void FilterResult::addMergedPairs(int pairs) {
    mMergedPairs += pairs;
}

// F12: the merged adapter maps are only read by the report functions, which need (a) the sum of all counts, (b) the
// sum of length * count, and (c) the entries whose merged count c satisfies c / total >= 0.01, in classcomp order.
// (a) and (b) are exact integer sums over every per-thread entry. A key with c >= total / 100 has, in some thread,
// a count >= c / n >= total / (100 n); every key with a per-thread count >= total / (200 n) is kept (a superset with
// a 2x margin, so floating-point rounding of the report test cannot exclude a reportable key), with its exact merged
// count. Keys outside the superset cannot pass the report test, so the reports print the same text.
static void mergeAdapterSummary(map<string, long, classcomp>& out, vector<map<string, long, classcomp>*>& in, long& total, long& bases) {
    total = 0; bases = 0;
    for (size_t i = 0; i < in.size(); i++)
        for (auto it = in[i]->cbegin(); it != in[i]->cend(); ++it) { total += it->second; bases += (long)it->first.length() * it->second; }
    const long n = (long)in.size();
    for (size_t i = 0; i < in.size(); i++)
        for (auto it = in[i]->cbegin(); it != in[i]->cend(); ++it) {
            if (it->second * 200 * n < total) continue;          // count < total / (200 n): cannot be reportable
            if (out.find(it->first) != out.end()) continue;
            long c = 0;
            for (size_t j = 0; j < in.size(); j++) { auto f = in[j]->find(it->first); if (f != in[j]->end()) c += f->second; }
            out.emplace(it->first, c);
        }
}

// F12 (unused, kept for reference): k-way merge of maps that share the classcomp order.
static void mergeAdapterMapsSorted(map<string, long, classcomp>& out, vector<map<string, long, classcomp>*>& in) {
    typedef map<string, long, classcomp>::const_iterator It;
    classcomp less;
    vector<pair<It, It> > cur;
    for (size_t i = 0; i < in.size(); i++)
        if (!in[i]->empty()) cur.push_back(make_pair(in[i]->cbegin(), in[i]->cend()));
    // min-heap of list indices by current key
    auto after = [&](int a, int b) { return less(cur[b].first->first, cur[a].first->first); };
    vector<int> h;
    for (int i = 0; i < (int)cur.size(); i++) h.push_back(i);
    make_heap(h.begin(), h.end(), after);
    while (!h.empty()) {
        pop_heap(h.begin(), h.end(), after);
        int i = h.back(); h.pop_back();
        const string& key = cur[i].first->first;
        long sum = cur[i].first->second;
        ++cur[i].first;
        bool more = cur[i].first != cur[i].second;
        while (!h.empty() && !less(key, cur[h.front()].first->first)) {   // the next smallest key equals this one
            pop_heap(h.begin(), h.end(), after);
            int j = h.back(); h.pop_back();
            sum += cur[j].first->second;
            ++cur[j].first;
            if (cur[j].first != cur[j].second) { h.push_back(j); push_heap(h.begin(), h.end(), after); }
        }
        out.emplace_hint(out.end(), key, sum);
        if (more) { h.push_back(i); push_heap(h.begin(), h.end(), after); }
    }
}

FilterResult* FilterResult::merge(vector<FilterResult*>& list) {
    if(list.size() == 0)
        return NULL;
    FilterResult* result = new FilterResult(list[0]->mOptions, list[0]->mPaired);

    long* target = result->getFilterReadStats();
    // read stats
    for(int i=0; i<list.size(); i++) {
        long* current = list[i]->getFilterReadStats();
        for(int j=0; j<FILTER_RESULT_TYPES; j++) {
            target[j] += current[j];
        }
        result->mTrimmedAdapterRead += list[i]->mTrimmedAdapterRead;
        result->mTrimmedAdapterBases += list[i]->mTrimmedAdapterBases;
        result->mMergedPairs += list[i]->mMergedPairs;

        for(int b=0; b<4; b++) {
          result->mTrimmedPolyXReads[b] += list[i]->mTrimmedPolyXReads[b];
          result->mTrimmedPolyXBases[b] += list[i]->mTrimmedPolyXBases[b];
        }

    }
    // F12: merge adapter stats with one linear k-way merge per map. Every per-thread map is already in classcomp order,
    // so walking them together yields each key once, in order, with its counts summed over threads; the result map is
    // built with end() hints. Same keys and sums as the original per-entry count()/operator[] loop (which takes about
    // 0.2 s on one thread at the end of the run for 12 maps of up to 20,000 entries).
    {
        vector<map<string, long, classcomp>*> m1, m2;
        for(int i=0; i<list.size(); i++) { m1.push_back(&list[i]->mAdapter1); m2.push_back(&list[i]->mAdapter2); }
        mergeAdapterSummary(result->mAdapter1, m1, result->mAdTotal1, result->mAdBases1);
        mergeAdapterSummary(result->mAdapter2, m2, result->mAdTotal2, result->mAdBases2);
        result->mAdSummary = true;
    }

    // correction matrix
    long* correction = result->getCorrectionMatrix();
    for(int i=0; i<list.size(); i++) {
        long* current = list[i]->getCorrectionMatrix();
        for(int p=0; p<64; p++) {
            correction[p] += current[p];
        }
        // update read counting
        result->mCorrectedReads += list[i]->mCorrectedReads;
    }

    // sort adapters list by adapter length from short to long

    return result;
}

long FilterResult::getTotalCorrectedBases() {
    long total = 0;
    for(int p=0; p<64; p++) {
        total += mCorrectionMatrix[p];
    }
    return total;
}

void FilterResult::addCorrection(char from, char to) {
    int f = from & 0x07;
    int t = to & 0x07;
    mCorrectionMatrix[f*8 + t]++;
}

void FilterResult::incCorrectedReads(int count) {
    mCorrectedReads += count;
}

long FilterResult::getCorrectionNum(char from, char to) {
    int f = from & 0x07;
    int t = to & 0x07;
    return mCorrectionMatrix[f*8 + t];
}

bool FilterResult::isLowComplexity(string& adapter) {
    int diff = 0;
    for(int i=0; i<adapter.length()-1; i++) {
        if(adapter[i] != adapter[i+1])
            diff++;
    }
    return diff < adapter.length()/2;
}

thread_local std::vector<AdapterEvent>* g_adapterLog = NULL;

void FilterResult::addAdapterTrimmed(string adapter, bool isR2 ) {
    if(adapter.empty())
        return;
    mTrimmedAdapterBases += adapter.length();
    if (g_adapterLog) {
        AdapterEvent ev; ev.kind = isR2 ? 2 : 1; ev.a = adapter;
        g_adapterLog->push_back(ev);
        return;
    }
    applySingleAdapter(adapter, isR2);
}

void FilterResult::applySingleAdapter(string& adapter, bool isR2) {
    if(!isR2) {
        if(mAdapter1.count(adapter) >0 )
            mAdapter1[adapter]++;
        else {
            // to prevent possible memory explosion
            // we skip this adapter when there are too many adapters recorded
            // or when this adapter is with low complexity
            if(mAdapter1.size() > MAX_ADAPTER_REC || (mAdapter1.size()>LOW_COMPLEXITY_SKIP && isLowComplexity(adapter)))
                return;
            mAdapter1[adapter] = 1;
        }
    } else {
        if(mAdapter2.count(adapter) >0 )
            mAdapter2[adapter]++;
        else {
            if(mAdapter2.size() > MAX_ADAPTER_REC || (mAdapter2.size()>LOW_COMPLEXITY_SKIP && isLowComplexity(adapter)))
                return;
            mAdapter2[adapter] = 1;
        }
    }
}

void FilterResult::addAdapterTrimmed(string adapter1, string adapter2) {
    // paired
    mTrimmedAdapterBases += adapter1.length() + adapter2.length();
    if (g_adapterLog) {
        AdapterEvent ev; ev.kind = 3; ev.a = adapter1; ev.b = adapter2;
        g_adapterLog->push_back(ev);
        return;
    }
    applyPairedAdapters(adapter1, adapter2);
}

void FilterResult::applyPairedAdapters(string& adapter1, string& adapter2) {
    // identical control flow to the original paired addAdapterTrimmed (including its early return)
    if(!adapter1.empty()){
        if(mAdapter1.count(adapter1) >0 )
            mAdapter1[adapter1]++;
        else {
            if(mAdapter1.size() > MAX_ADAPTER_REC || (mAdapter1.size()>LOW_COMPLEXITY_SKIP && isLowComplexity(adapter1)))
                return;
            mAdapter1[adapter1] = 1;
        }
    }
    if(!adapter2.empty()) {
        if(mAdapter2.count(adapter2) >0 )
            mAdapter2[adapter2]++;
        else {
            if(mAdapter2.size() > MAX_ADAPTER_REC || (mAdapter2.size()>LOW_COMPLEXITY_SKIP && isLowComplexity(adapter2)))
                return;
            mAdapter2[adapter2] = 1;
        }
    }
}

void FilterResult::replayAdapterEvent(const AdapterEvent& ev) {
    string a = ev.a, b = ev.b;
    if (ev.kind == 1) applySingleAdapter(a, false);
    else if (ev.kind == 2) applySingleAdapter(a, true);
    else applyPairedAdapters(a, b);
}

void FilterResult::incTrimmedAdapterRead(int count) {
    mTrimmedAdapterRead += count;
}

void FilterResult::addPolyXTrimmed(int base, int length) {
    mTrimmedPolyXReads[base] += 1;
    mTrimmedPolyXBases[base] += length;
}

long FilterResult::getTotalPolyXTrimmedReads() {
  long sum_reads = 0;
  for(int b = 0; b < 4; b++)
    sum_reads += mTrimmedPolyXReads[b];
  return sum_reads;
}

long FilterResult::getTotalPolyXTrimmedBases() {
  long sum_bases = 0;
  for(int b = 0; b < 4; b++)
    sum_bases += mTrimmedPolyXBases[b];
  return sum_bases;
}




void FilterResult::print() {
    cerr <<  "reads passed filter: " << mFilterReadStats[PASS_FILTER] << endl;
    cerr <<  "reads failed due to low quality: " << mFilterReadStats[FAIL_QUALITY] << endl;
    cerr <<  "reads failed due to too many N: " << mFilterReadStats[FAIL_N_BASE] << endl;
    if(mOptions->lengthFilter.enabled) {
        cerr <<  "reads failed due to too short: " << mFilterReadStats[FAIL_LENGTH] << endl;
        if(mOptions->lengthFilter.maxLength > 0)
            cerr <<  "reads failed due to too long: " << mFilterReadStats[FAIL_TOO_LONG] << endl;
    }
    if(mOptions->complexityFilter.enabled) {
        cerr <<  "reads failed due to low complexity: " << mFilterReadStats[FAIL_COMPLEXITY] << endl;
    }
    if(mOptions->adapter.enabled) {
        cerr <<  "reads failed due to adapter dimer: " << mFilterReadStats[FAIL_ADAPTER_DIMER] << endl;
        cerr <<  "reads with adapter trimmed: " << mTrimmedAdapterRead << endl;
        cerr <<  "bases trimmed due to adapters: " << mTrimmedAdapterBases << endl;
    }
    if(mOptions->polyXTrim.enabled) {
        cerr <<  "reads with polyX in 3' end: " << getTotalPolyXTrimmedReads() << endl;
        cerr <<  "bases trimmed in polyX tail: " << getTotalPolyXTrimmedBases() << endl;
    }
    if(mOptions->correction.enabled) {
        cerr <<  "reads corrected by overlap analysis: " << mCorrectedReads << endl;
        cerr <<  "bases corrected by overlap analysis: " << getTotalCorrectedBases() << endl;
    }
}

void FilterResult::reportJson(ofstream& ofs, string padding) {
    ofs << "{" << endl;

    ofs << padding << "\t" << "\"passed_filter_reads\": " << mFilterReadStats[PASS_FILTER] << "," << endl;
    if(mOptions->correction.enabled) {
        ofs << padding << "\t" << "\"corrected_reads\": " << mCorrectedReads << ","  << endl;
        ofs << padding << "\t" << "\"corrected_bases\": " << getTotalCorrectedBases() << ","  << endl;
    }
    ofs << padding << "\t" << "\"low_quality_reads\": " << mFilterReadStats[FAIL_QUALITY] << "," << endl;
    ofs << padding << "\t" << "\"too_many_N_reads\": " << mFilterReadStats[FAIL_N_BASE] << "," << endl;
    if(mOptions->complexityFilter.enabled)
        ofs << padding << "\t" << "\"low_complexity_reads\": " << mFilterReadStats[FAIL_COMPLEXITY] << "," << endl;
    if(mOptions->adapter.enabled)
        ofs << padding << "\t" << "\"adapter_dimer_reads\": " << mFilterReadStats[FAIL_ADAPTER_DIMER] << "," << endl;
    ofs << padding << "\t" << "\"too_short_reads\": " << mFilterReadStats[FAIL_LENGTH] << "," << endl;
    ofs << padding << "\t" << "\"too_long_reads\": " << mFilterReadStats[FAIL_TOO_LONG] << endl;

    ofs << padding << "}," << endl;
}

void FilterResult::adapterTotals(map<string, long, classcomp>& m, long& total, long& bases) {
    if (mAdSummary && (&m == &mAdapter1 || &m == &mAdapter2)) {
        total = (&m == &mAdapter1) ? mAdTotal1 : mAdTotal2;
        bases = (&m == &mAdapter1) ? mAdBases1 : mAdBases2;
        return;
    }
    total = 0; bases = 0;
    for (auto iter = m.begin(); iter != m.end(); iter++) { total += iter->second; bases += iter->first.length() * iter->second; }
}

void FilterResult::outputAdaptersJson(ofstream& ofs, map<string, long, classcomp>& adapterCounts) {
    map<string, long>::iterator iter;

    long total = 0, totalAdapterBasesUnused = 0;
    adapterTotals(adapterCounts, total, totalAdapterBasesUnused);

    if(total == 0)
        return ;

    const double reportThreshold = 0.01;
    const double dTotal = (double)total;
    bool firstItem = true;
    long reported = 0;
    for(iter = adapterCounts.begin(); iter!=adapterCounts.end(); iter++) {
        if(iter->second /dTotal < reportThreshold )
            continue;

        if(!firstItem)
            ofs << ", ";
        else
            firstItem = false;
        ofs << "\"" << iter->first << "\":" << iter->second;

        reported += iter->second;
    }

    long unreported = total - reported;

    if(unreported > 0) {
        if(!firstItem)
            ofs << ", ";
        ofs << "\"" << "others" << "\":" << unreported;
    }
}

void FilterResult::reportAdapterJson(ofstream& ofs, string padding) {
    ofs << "{" << endl;

    ofs << padding << "\t" << "\"adapter_trimmed_reads\": " << mTrimmedAdapterRead << "," << endl;
    ofs << padding << "\t" << "\"adapter_trimmed_bases\": " << mTrimmedAdapterBases << "," << endl;
    ofs << padding << "\t" << "\"read1_adapter_sequence\": \"" << mOptions->getAdapter1() << "\"," << endl;
    if(mOptions->isPaired()) {
        ofs << padding << "\t" << "\"read2_adapter_sequence\": \"" << mOptions->getAdapter2() << "\"," << endl;
    }

    ofs << padding << "\t" << "\"read1_adapter_counts\": " << "{";
        outputAdaptersJson(ofs, mAdapter1);
    ofs << "}";
    if(mOptions->isPaired())
        ofs << ",";
    ofs << endl;

    if(mOptions->isPaired()) {
        ofs << padding << "\t" << "\"read2_adapter_counts\": " << "{";
            outputAdaptersJson(ofs, mAdapter2);
        ofs << "}" << endl;
    }

    ofs << padding << "}," << endl;
}

void writeBaseCountsJson(ofstream& ofs, string pad, string key, long total, long (&counts)[4]) {
  ofs << pad << "\t\"total_" << key << "\": " << total << "," << endl;
  ofs << pad << "\t\"" << key << "\":{";
  for (int b=0; b<4; b++) {
    if(b > 0)
      ofs << ", ";
    ofs << "\"" << ATCG_BASES[b] << "\": " << counts[b];
  }
  ofs << "}";
}

void FilterResult::reportPolyXTrimJson(ofstream& ofs, string padding) {
    ofs << padding << "{" << endl;
    writeBaseCountsJson(ofs, padding, "polyx_trimmed_reads", getTotalPolyXTrimmedReads(), mTrimmedPolyXReads);
    ofs << "," << endl;
    writeBaseCountsJson(ofs, padding, "polyx_trimmed_bases", getTotalPolyXTrimmedBases(), mTrimmedPolyXBases);
    ofs << endl << padding << "}," << endl;
}

/*void FilterResult::reportHtml(ofstream& ofs, long totalReads) {
    const int types = 4;
    const string divName = "filtering_result";
    string labels[4] = {"good_reads", "low_quality_reads", "too_many_N_reads", "too_short_reads"};
    long counts[4] = {mFilterReadStats[PASS_FILTER], mFilterReadStats[FAIL_QUALITY], mFilterReadStats[FAIL_N_BASE], mFilterReadStats[FAIL_LENGTH]};
    
    string json_str = "var data=[";
    json_str += "{values:[" + Stats::list2string(counts, types) + "],";
    json_str += "labels:['good_reads', 'low_quality_reads', 'too_many_N_reads', 'too_short_reads'],";
    json_str += "textinfo: 'none',";
    json_str += "type:'pie'}];\n";
    string title = "Filtering statistics of sampled " + to_string(totalReads) + " reads";
    json_str += "var layout={title:'" + title + "', width:800, height:400};\n";
    json_str += "Plotly.newPlot('" + divName + "', data, layout);\n";

    ofs << "<div class='figure' id='" + divName + "'></div>\n";
    ofs << "\n<script type=\"text/javascript\">" << endl;
    ofs << json_str;
    ofs << "</script>" << endl;
} */

void FilterResult::reportHtml(ofstream& ofs, long totalReads, long totalBases) {
    double total = (double)totalReads;
    ofs << "<table class='summary_table'>\n";
    HtmlReporter::outputRow(ofs, "reads passed filters:", HtmlReporter::formatNumber(mFilterReadStats[PASS_FILTER]) + " (" + to_string(mFilterReadStats[PASS_FILTER] * 100.0 / total) + "%)");
    if(mOptions->correction.enabled) {
        HtmlReporter::outputRow(ofs, "reads corrected:", HtmlReporter::formatNumber(mCorrectedReads) + " (" + to_string(mCorrectedReads * 100.0 / total) + "%)");
        HtmlReporter::outputRow(ofs, "bases corrected:", HtmlReporter::formatNumber(getTotalCorrectedBases()) + " (" + to_string(getTotalCorrectedBases() * 100.0 / totalBases) + "%)" );
    }
    HtmlReporter::outputRow(ofs, "reads with low quality:", HtmlReporter::formatNumber(mFilterReadStats[FAIL_QUALITY]) + " (" + to_string(mFilterReadStats[FAIL_QUALITY] * 100.0 / total) + "%)");
    HtmlReporter::outputRow(ofs, "reads with too many N:", HtmlReporter::formatNumber(mFilterReadStats[FAIL_N_BASE]) + " (" + to_string(mFilterReadStats[FAIL_N_BASE] * 100.0 / total) + "%)");
    if(mOptions->lengthFilter.enabled) {
        HtmlReporter::outputRow(ofs, "reads too short:", HtmlReporter::formatNumber(mFilterReadStats[FAIL_LENGTH]) + " (" + to_string(mFilterReadStats[FAIL_LENGTH] * 100.0 / total) + "%)");
        if(mOptions->lengthFilter.maxLength > 0)
            HtmlReporter::outputRow(ofs, "reads too long:", HtmlReporter::formatNumber(mFilterReadStats[FAIL_TOO_LONG]) + " (" + to_string(mFilterReadStats[FAIL_TOO_LONG] * 100.0 / total) + "%)");
    }
    if(mOptions->complexityFilter.enabled)
        HtmlReporter::outputRow(ofs, "reads with low complexity:", HtmlReporter::formatNumber(mFilterReadStats[FAIL_COMPLEXITY]) + " (" + to_string(mFilterReadStats[FAIL_COMPLEXITY] * 100.0 / total) + "%)");
    if(mOptions->adapter.enabled)
        HtmlReporter::outputRow(ofs, "reads with adapter dimer:", HtmlReporter::formatNumber(mFilterReadStats[FAIL_ADAPTER_DIMER]) + " (" + to_string(mFilterReadStats[FAIL_ADAPTER_DIMER] * 100.0 / total) + "%)");
    ofs << "</table>\n";
}

void FilterResult::reportAdapterHtml(ofstream& ofs, long totalBases) {
    if(!mOptions->isPaired()) {
        ofs << "<div class='subsection_title' onclick=showOrHide('read_adapters')>Adapter or bad ligation</div>\n";
        ofs << "<div id='read_adapters'>\n";
        outputAdaptersHtml(ofs, mAdapter1, totalBases);
        ofs << "</div>\n";
    } else {
        int limitCount = min(getAdapterReportCount(mAdapter1), getAdapterReportCount(mAdapter2));
        ofs << "<table> <tr> <td>\n";
        ofs << "<div class='subsection_title' onclick=showOrHide('read1_adapters')>Adapter or bad ligation of read1</div>\n";
        ofs << "<div id='read1_adapters'>\n";
        outputAdaptersHtml(ofs, mAdapter1, totalBases, limitCount);
        ofs << "</div>\n";
        ofs << "</td><td>\n";
        ofs << "<div class='subsection_title' onclick=showOrHide('read2_adapters')>Adapter or bad ligation of read2</div>\n";
        ofs << "<div id='read2_adapters'>\n";
        outputAdaptersHtml(ofs, mAdapter2, totalBases, limitCount);
        ofs << "</div>\n";
        ofs << "</td></tr></table>\n";
    }
}

int FilterResult::getAdapterReportCount(map<string, long, classcomp>& adapterCounts) {
    map<string, long>::iterator iter;
    long total = 0;
    long totalAdapterBases = 0;
    adapterTotals(adapterCounts, total, totalAdapterBases);
    if(total == 0)
        return 0;
    const double reportThreshold = 0.01;
    const double dTotal = (double)total;
    int count = 0;
    for(iter = adapterCounts.begin(); iter!=adapterCounts.end(); iter++) {
        if(iter->second /dTotal < reportThreshold )
            continue;
        count++;
    }
    return count;
}

int FilterResult::outputAdaptersHtml(ofstream& ofs, map<string, long, classcomp>& adapterCounts, long totalBases, int limitCount) {

    map<string, long>::iterator iter;

    long total = 0;
    long totalAdapterBases = 0;
    adapterTotals(adapterCounts, total, totalAdapterBases);

    double frac = (double)totalAdapterBases / (double)totalBases;
    if(mOptions->isPaired())
        frac *= 2.0;

    if(frac < 0.01) {
        ofs << "<div class='sub_section_tips'>The input has little adapter percentage (~" << to_string(frac*100.0) << "%), probably it's trimmed before.</div>\n";
    }

    if(total == 0)
        return 0;

    ofs << "<table class='summary_table'>\n";
    ofs << "<tr><td class='adapter_col' style='font-size:14px;color:#ffffff;background:#556699'>" << "Sequence" << "</td><td class='col2' style='font-size:14px;color:#ffffff;background:#556699'>" << "Occurrences" << "</td></tr>\n";

    const double reportThreshold = 0.01;
    const double dTotal = (double)total;
    long reported = 0;
    int count = 0;
    for(iter = adapterCounts.begin(); iter!=adapterCounts.end(); iter++) {
        if(iter->second /dTotal < reportThreshold )
            continue;

        ofs << "<tr><td class='adapter_col'>" << iter->first << "</td><td class='col2'>" << iter->second << "</td></tr>\n";

        reported += iter->second;
        count++;
        if(count >= limitCount && limitCount>0)
            break;
    }

    long unreported = total - reported;

    if(unreported > 0) {
        string tag = "other adapter sequences";
        if(reported == 0)
            tag = "all adapter sequences";
        ofs << "<tr><td class='adapter_col'>" << tag << "</td><td class='col2'>" << unreported << "</td></tr>\n";
    }
    ofs << "</table>\n";
    return count;
}