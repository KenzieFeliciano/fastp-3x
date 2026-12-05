#include <atomic>
/*
MIT License

Copyright (c) 2021 Shifu Chen <chen@haplox.com>

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
*/

#include <stdint.h>
#include "fastqreader.h"
#include "util.h"
#include "bgzf.h"
#include "fastinflate.h"
#include <string.h>
#include <cassert>
#include <sys/stat.h>
#if defined(__aarch64__)
#include <arm_neon.h>
#endif

#define FQ_BUF_SIZE (1<<23)
#define IGZIP_IN_BUF_SIZE (1<<22)
#define GZIP_HEADER_BYTES_REQ (1<<16)

// F16 r7: late line-ending compatibility, ported from ../2026-11-11-late-line-endings/reader-fix.patch (the fix the
// F-series never carried). Every decoded chunk and chunk seam is checked for CR or an empty line; the first dirty
// chunk is never parsed by the candidate. The record in progress is re-read with the unchanged ISA-L reader replayed
// from the start of the file to the record's decoded byte offset (original chunk geometry).
namespace {
// The current record still belongs to the reader when this is thrown.
struct ReplayWithIsal {};
}

// F16 memory accounting (FASTP_DEBUG_MEM): live chunk-buffer bytes of all readers and their high-water mark
static std::atomic<long> gRbLive(0), gRbLiveHW(0);
static inline void rbAdd(long v) { long n = gRbLive.fetch_add(v) + v; long c = gRbLiveHW.load(); while (n > c && !gRbLiveHW.compare_exchange_weak(c, n)) {} }
void FastqReader::memReport() {
    if (getenv("FASTP_DEBUG_MEM"))
        fprintf(stderr, "RBUF chunk-buffer HW %.1f MiB (now %.1f MiB)\n", gRbLiveHW.load() / 1048576.0, gRbLive.load() / 1048576.0);
}

FastqReader::FastqReader(string filename, bool hasQuality, bool phred64, int bgzfThreadBudget, bool baselineInflate, bool evalSmall){
	mBaselineInflate = baselineInflate;
	mFilename = filename;
	mZipped = false;
	mFile = NULL;
	mStdinMode = false;
	// FI_FRONT writable bytes precede every decode buffer (the inflater keeps its 32 KiB history there)
	mFastqBuf = new char[FQ_BUF_SIZE + FI_FRONT] + FI_FRONT;
	rbAdd(FQ_BUF_SIZE + FI_FRONT);
	mOrigFastqBuf = mFastqBuf;
	mBufDataLen = 0;
	mBufUsedLen = 0;
	mHasNoLineBreakAtEnd = false;
	mGzipInputBufferSize = IGZIP_IN_BUF_SIZE;
	mGzipInputBuffer = new unsigned char[mGzipInputBufferSize];
	mGzipOutputBufferSize = FQ_BUF_SIZE;
	mGzipOutputBuffer = (unsigned char*)mFastqBuf;
	// F12: evaluator readers that only look at the first records (read length, two-colour check) read 256 KiB and
	// inflate at most 1 MiB per refill instead of 4 MiB / 8 MiB; the records they see are the same.
	if (evalSmall) { mGzipInputBufferSize = 1 << 18; mGzipOutputBufferSize = 1 << 20; }
	mCounter = 0;
	mPhred64 = phred64;
	mHasQuality = hasQuality;
	mHasNoLineBreakAtEnd = false;
	mGzipInputUsedBytes = 0;
	mReadPool = NULL;
	mBgzfReader = NULL;
	mBgzfThreadBudget = bgzfThreadBudget;
	mUseZlib = false;
	mFi = NULL;
	mZMemberDone = false;
	mAsync = false;
	mAsyncFinished = false;
	mAsyncStop = false;
	mAsyncProducerDone = false;
	mAsyncThread = NULL;
	memset(&mZ, 0, sizeof(mZ));
	init();
}

void FastqReader::stopAsyncInflate() {
	if (mAsyncThread) {
		{ std::lock_guard<std::mutex> lk(mAsyncMtx); mAsyncStop = true; }
		mAsyncCV.notify_all();
		mAsyncThread->join();
		delete mAsyncThread;
		mAsyncThread = NULL;
		for (size_t i = 0; i < mAsyncAll.size(); i++) { delete[] mAsyncAll[i]; rbAdd(-(long)(FQ_BUF_SIZE + FI_FRONT)); }
		mAsyncAll.clear();
		mAsyncFree.clear();
		mAsyncQueue.clear();
		mFastqBuf = mOrigFastqBuf;
	}
	mAsync = false;
	mAsyncEndParked = false;
}

FastqReader::~FastqReader(){
	stopAsyncInflate();
	if (mBgzfReader) {
		delete mBgzfReader;
		mBgzfReader = NULL;
	}
	if (mFi) {
		fi_free(mFi);
		mFi = NULL;
	} else if (mUseZlib) {
		inflateEnd(&mZ);
	}
	mUseZlib = false;
	close();
	delete[] (mOrigFastqBuf - FI_FRONT);
	rbAdd(-(long)(FQ_BUF_SIZE + FI_FRONT));
	delete[] mGzipInputBuffer;
}

bool FastqReader::hasNoLineBreakAtEnd() {
	return mHasNoLineBreakAtEnd;
}

void FastqReader::setReadPool(ReadPool* rp) {
	mReadPool = rp;
}


bool FastqReader::bufferFinished() {
	if(mAsync)
		return mAsyncFinished;
	if(mBgzfReader) {
		return mBufDataLen == 0;  // BgzfMtReader returns 0 on EOF
	} else if(mZipped) {
		return eof() && mGzipState.avail_in == 0;
	} else {
		return eof();
	}
}

void FastqReader::readToBufIgzip(){
	mBufDataLen = 0;
	while(mBufDataLen == 0) {
		if(eof() && mGzipState.avail_in==0)
			return;
		if (mGzipState.avail_in == 0) {
			mGzipState.next_in = mGzipInputBuffer;
			mGzipState.avail_in = fread(mGzipState.next_in, 1, mGzipInputBufferSize, mFile);
			mGzipInputUsedBytes += mGzipState.avail_in;
		}
		mGzipState.next_out = mGzipOutputBuffer;
		mGzipState.avail_out = mGzipOutputBufferSize;

		int ret = isal_inflate(&mGzipState);
		if (ret != ISAL_DECOMP_OK) {
			error_exit("igzip: encountered while decompressing file: " + mFilename);
		}
		mBufDataLen = mGzipState.next_out - mGzipOutputBuffer;
		if(eof() || mGzipState.avail_in>0)
			break;
	}
	// this block is finished
	if(mGzipState.block_state == ISAL_BLOCK_FINISH) {
		// a new block begins
		if(!eof() || mGzipState.avail_in > 0) {
			if (mGzipState.avail_in == 0) {
				isal_inflate_reset(&mGzipState);
				mGzipState.next_in = mGzipInputBuffer;
				mGzipState.avail_in = fread(mGzipState.next_in, 1, mGzipInputBufferSize, mFile);
				mGzipInputUsedBytes += mGzipState.avail_in;
			} else if (mGzipState.avail_in >= GZIP_HEADER_BYTES_REQ){
				unsigned char* old_next_in = mGzipState.next_in;
				size_t old_avail_in = mGzipState.avail_in;
				isal_inflate_reset(&mGzipState);
				mGzipState.avail_in = old_avail_in;
				mGzipState.next_in = old_next_in;
			} else {
				size_t old_avail_in = mGzipState.avail_in;
				memmove(mGzipInputBuffer, mGzipState.next_in, mGzipState.avail_in);
				size_t added = 0;
				if(!eof()) {
					added = fread(mGzipInputBuffer + mGzipState.avail_in, 1, mGzipInputBufferSize - mGzipState.avail_in, mFile);
					mGzipInputUsedBytes += added;
				}
				isal_inflate_reset(&mGzipState);
				mGzipState.next_in = mGzipInputBuffer;
				mGzipState.avail_in = old_avail_in + added;
			}
			int ret = isal_read_gzip_header(&mGzipState, &mGzipHeader);
			if (ret != ISAL_DECOMP_OK) {
				error_exit("igzip: invalid gzip header found");
			}
		}
	}

	if(eof() && mGzipState.avail_in == 0) {
		// all data was processed - fail if not at logical end of zip file (truncated?)
		if (mGzipState.block_state != ISAL_BLOCK_FINISH || !mGzipState.bfinal) {
			error_exit("igzip: unexpected eof");
		}
	}
}

int FastqReader::inflateChunkZlib(char* out, bool* finished){
	// r7: decode errors are returned (-1 format, -2 unexpected eof, -3 bad header) instead of exiting here, so a
	// guarded reader can replay with ISA-L and report the error exactly as the baseline does; readToBuf() reports
	// them otherwise, with the same messages as before.
	if (mFi) {
		int fin = 0;
		long n;
		do {
			n = fi_read(mFi, (unsigned char*)out, mGzipOutputBufferSize, &fin);
			if (n < 0)
				return static_cast<int>(n);
		} while (n == 0 && !fin);
		// bufferFinished() == eof() && avail_in == 0; getBytes() == consumed compressed bytes
		mGzipState.avail_in = fin ? 0 : 1;
		mGzipInputUsedBytes = fi_in_bytes(mFi) + mGzipState.avail_in;
		*finished = eof() && fin;
		return (int)n;
	}
	int len = 0;
	while(len == 0) {
		if (mZ.avail_in == 0 && !eof()) {
			mZ.next_in = mGzipInputBuffer;
			mZ.avail_in = (uInt)fread(mGzipInputBuffer, 1, mGzipInputBufferSize, mFile);
			mGzipInputUsedBytes += mZ.avail_in;
		}
		if (mZMemberDone) {
			if (mZ.avail_in == 0) {
				if (eof())
					break;
				continue;
			}
			inflateReset(&mZ);
			mZMemberDone = false;
		}
		mZ.next_out = (Bytef*)out;
		mZ.avail_out = (uInt)mGzipOutputBufferSize;
		int ret = inflate(&mZ, Z_NO_FLUSH);
		if (ret == Z_STREAM_END)
			mZMemberDone = true;
		else if (ret != Z_OK && ret != Z_BUF_ERROR)
			return -1;
		len = (int)(mZ.next_out - (Bytef*)out);
		if (len == 0 && !mZMemberDone && mZ.avail_in == 0 && eof())
			return -2;
	}
	// bufferFinished() is eof() && mGzipState.avail_in == 0: report "more pending" until the
	// final member has ended and every input byte is consumed (zlib may hold pending output).
	bool more = (mZ.avail_in > 0) || !mZMemberDone;
	mGzipState.avail_in = more ? (mZ.avail_in > 0 ? mZ.avail_in : 1) : 0;
	*finished = eof() && !more;
	return len;
}

#include <pthread/qos.h>
#include <sys/resource.h>
void FastqReader::asyncProducer() {
	// QP1 (diagnostic): optional QoS for the inflating producer, e.g. FASTP_QOS_I=ut to steer it toward E-cores.
	if (const char* v = getenv("FASTP_QOS_I")) {
		qos_class_t q = QOS_CLASS_DEFAULT;
		if (!strcmp(v, "bg")) q = QOS_CLASS_BACKGROUND; else if (!strcmp(v, "ut")) q = QOS_CLASS_UTILITY;
		else if (!strcmp(v, "in")) q = QOS_CLASS_USER_INITIATED; else if (!strcmp(v, "ui")) q = QOS_CLASS_USER_INTERACTIVE;
		pthread_set_qos_class_self_np(q, 0);
        setiopolicy_np(IOPOL_TYPE_DISK, IOPOL_SCOPE_THREAD, IOPOL_IMPORTANT);   // placement only: keep normal disk priority
	}
	for (;;) {
		char* buf = NULL;
		{
			std::unique_lock<std::mutex> lk(mAsyncMtx);
			while (!mAsyncStop && mAsyncFree.empty())
				mAsyncCV.wait(lk);
			if (mAsyncStop)
				break;
			buf = mAsyncFree.back();
			mAsyncFree.pop_back();
		}
		bool finished = false;
		int len = inflateChunkZlib(buf, &finished);
		// r7: a speculative decode error ends production; it is reported only if the consumer needs this chunk.
		finished = finished || len < 0;
		{
			std::lock_guard<std::mutex> lk(mAsyncMtx);
			AsyncChunk ch; ch.buf = buf; ch.len = len; ch.finished = finished;
			mAsyncQueue.push_back(ch);
			if (finished)
				mAsyncProducerDone = true;
		}
		mAsyncCV.notify_all();
		if (finished)
			break;
	}
	std::lock_guard<std::mutex> lk(mAsyncMtx);
	mAsyncProducerDone = true;
	mAsyncCV.notify_all();
}

bool FastqReader::startAsyncInflate() {
	// only for the zlib-ng single-stream path, and only when the first chunk did not end the input
	if (!mUseZlib || mBgzfReader || mAsync || bufferFinished())
		return false;
	// F16: FASTP_ASYNC_BUFS extra chunk buffers (default 1; F12 used 4). The original buffer joins the cycle once its
	// first chunk is consumed (readToBuf), so the default is plain double buffering: one chunk parsed while the next
	// is inflated. F12's 4 extras plus an idle original held 32 MB more per input file than stock (runs/memsnap).
	static const int nb = getenv("FASTP_ASYNC_BUFS") ? std::max(1, atoi(getenv("FASTP_ASYNC_BUFS"))) : 1;
	for (int i = 0; i < nb; i++) {
		char* b = new char[FQ_BUF_SIZE + FI_FRONT];
		rbAdd(FQ_BUF_SIZE + FI_FRONT);
		mAsyncAll.push_back(b);
		mAsyncFree.push_back(b + FI_FRONT);
	}
	mAsyncEndParked = false;
	mAsync = true;
	mAsyncFinished = false;
	mAsyncThread = new std::thread(&FastqReader::asyncProducer, this);
	return true;
}

void FastqReader::readToBuf() {
	mChunkStart += mBufDataLen;
	mBufDataLen = 0;
	mReplayRequired = false;
	if(mBgzfReader) {
		mBufDataLen = mBgzfReader->read(mFastqBuf, FQ_BUF_SIZE);
	} else if(mAsync) {
		// hand the consumed buffer back and take the next decompressed chunk, in order
		std::unique_lock<std::mutex> lk(mAsyncMtx);
		// F16: every consumed chunk buffer, including the original one, goes back to the cycle; only the end-of-data
		// state (mFastqBuf parked on the original with no chunk) hands nothing back
		if (!mAsyncEndParked)
			mAsyncFree.push_back(mFastqBuf);
		mAsyncCV.notify_all();
		while (mAsyncQueue.empty() && !mAsyncProducerDone)
			mAsyncCV.wait(lk);
		if (!mAsyncQueue.empty()) {
			AsyncChunk ch = mAsyncQueue.front();
			mAsyncQueue.pop_front();
			mFastqBuf = ch.buf;
			mBufDataLen = ch.len;
			mAsyncFinished = ch.finished;
		} else {
			mFastqBuf = mOrigFastqBuf;
			mBufDataLen = 0;
			mAsyncFinished = true;
			mAsyncEndParked = true;
		}
		lk.unlock();
		mAsyncCV.notify_all();
	} else if(mZipped && mUseZlib) {
		bool finished = false;
		mBufDataLen = inflateChunkZlib(mFastqBuf, &finished);
	} else if(mZipped) {
		readToBufIgzip();
	} else {
		if(!eof())
			mBufDataLen = fread(mFastqBuf, 1, FQ_BUF_SIZE, mFile);
	}
	mBufUsedLen = 0;
	if (mBufDataLen < 0) {
		const int error = mBufDataLen;
		mBufDataLen = 0;
		if (mGuardLineEndings) {
			mReplayRequired = true;     // ISA-L replays to this point and reports the error as the baseline does
			return;
		}
		if (error == -2)
			error_exit("igzip: unexpected eof");
		if (error == -3)
			error_exit("igzip: invalid gzip header found");
		error_exit("igzip: encountered while decompressing file: " + mFilename);
	}
	if (mGuardLineEndings && mBufDataLen > 0) {
		mReplayRequired = chunkNeedsBaselineReader();
		mPreviousEndedLf = mFastqBuf[mBufDataLen - 1] == '\n';
	}

	if(bufferFinished() && mBufDataLen>0) {
		if(mFastqBuf[mBufDataLen-1] != '\n') {
			mHasNoLineBreakAtEnd = true;
			mReplayRequired = mGuardLineEndings;
		}
	}
}

void FastqReader::init(){
	if (ends_with(mFilename, ".gz")){
		mFile = fopen(mFilename.c_str(), "rb");
		if(mFile == NULL) {
			error_exit("Failed to open file: " + mFilename);
		}
		// r7: only streams that can be replayed (regular files) use the candidate decoder; others keep the
		// original ISA-L path. The baseline's BGZF probing is unchanged, including on nonregular files.
#if defined(__aarch64__)
		struct stat info;
		const bool replayable = fstat(fileno(mFile), &info) == 0 && S_ISREG(info.st_mode);
#endif

		// Check for BGZF format — use parallel decompression if detected
		if (isBgzf(mFile)) {
			fseek(mFile, 0, SEEK_SET);
			mBgzfReader = new BgzfMtReader(mFile, mBgzfThreadBudget);
			mZipped = true;
			readToBuf();
			return;
		}

		initIsal();
		mZipped = true;
#if defined(__aarch64__)
		if (replayable && !mBaselineInflate && !getenv("FASTP_DISABLE_ZLIBNG")) {
			// Header validated exactly as before; the candidate decoder decodes the same stream from its
			// start (it takes over the bytes already read for the header check).
			mUseZlib = true;
			mGuardLineEndings = !getenv("FASTP_DISABLE_LINE_GUARD");
			mZMemberDone = false;
			mGzipState.avail_in = (uInt)mGzipInputUsedBytes;
			if (!getenv("FASTP_DISABLE_FASTINFLATE")) {
				mFi = fi_new(mFile, mGzipInputBuffer, mGzipInputUsedBytes);
			} else {
				if (inflateInit2(&mZ, 31) != Z_OK)
					error_exit("zlib: inflateInit2 failed");
				mZ.next_in = mGzipInputBuffer;
				mZ.avail_in = (uInt)mGzipInputUsedBytes;
			}
		}
#endif
	}
	else {
		if(mFilename == "/dev/stdin") {
			mFile = stdin;
		}
		else
			mFile = fopen(mFilename.c_str(), "rb");
		if(mFile == NULL) {
			error_exit("Failed to open file: " + mFilename);
		}
		mZipped = false;
	}
	readToBuf();
	// The unchanged line reader parses CR/LF and empty lines differently depending on where decode
	// chunks end, and the candidate decoder's chunk ends differ from ISA-L's. r7: every chunk is checked
	// (readToBuf); a dirty first chunk means decoding this file with the unchanged ISA-L reader from its start.
	if (mReplayRequired)
		switchToIsal(0);
}

void FastqReader::initIsal() {
	// the baseline's ISA-L setup and header check, unchanged
	isal_gzip_header_init(&mGzipHeader);
	isal_inflate_init(&mGzipState);
	mGzipState.crc_flag = ISAL_GZIP_NO_HDR_VER;
	mGzipState.next_in = mGzipInputBuffer;
	mGzipState.avail_in = fread(mGzipState.next_in, 1, mGzipInputBufferSize, mFile);
	mGzipInputUsedBytes += mGzipState.avail_in;
	int ret = isal_read_gzip_header(&mGzipState, &mGzipHeader);
	if (ret != ISAL_DECOMP_OK) {
		error_exit("igzip: Error invalid gzip header found: "  + mFilename);
	}
}

bool FastqReader::chunkNeedsBaselineReader() const {
	// A single LF at the start of a later chunk may terminate a spanning line.
	// Only CR or an empty line requires the original decoder's chunk geometry.
	const char* bytes = mFastqBuf;
	int i = 0;
	bool previousLf = mPreviousEndedLf;
#if defined(__aarch64__)
	const uint8x16_t cr = vdupq_n_u8('\r'), lf = vdupq_n_u8('\n');
	uint8x16_t previous = vdupq_n_u8(previousLf ? 255 : 0);
	for (; i + 64 <= mBufDataLen; i += 64) {
		uint8x16_t suspect = vdupq_n_u8(0);
		for (int lane = 0; lane < 64; lane += 16) {
			const uint8x16_t block = vld1q_u8(reinterpret_cast<const uint8_t*>(bytes + i + lane));
			const uint8x16_t lines = vceqq_u8(block, lf);
			suspect = vorrq_u8(suspect, vorrq_u8(vceqq_u8(block, cr),
			                                   vandq_u8(lines, vextq_u8(previous, lines, 15))));
			previous = lines;
		}
		if (vmaxvq_u8(suspect))
			return true;
	}
	previousLf = vgetq_lane_u8(previous, 15) != 0;
#endif
	for (; i < mBufDataLen; ++i) {
		const char byte = bytes[i];
		if (byte == '\r' || (byte == '\n' && previousLf))
			return true;
		previousLf = byte == '\n';
	}
	return false;
}

void FastqReader::switchToIsal(uint64_t recordStart) {
	stopAsyncInflate();
	if (fseek(mFile, 0, SEEK_SET) != 0)
		error_exit("igzip: cannot rewind file for line-ending compatibility: " + mFilename);
	clearerr(mFile);
	if (mFi) {
		fi_free(mFi);
		mFi = NULL;
	} else {
		inflateEnd(&mZ);
	}
	mUseZlib = false;
	mGuardLineEndings = false;
	mZMemberDone = false;
	mGzipInputUsedBytes = 0;
	mBufDataLen = 0;
	mBufUsedLen = 0;
	mHasNoLineBreakAtEnd = false;
	mChunkStart = 0;
	mGzipOutputBuffer = reinterpret_cast<unsigned char*>(mOrigFastqBuf);
	initIsal();
	readToBuf();
	// Preserve an exhausted chunk at equality. Advancing eagerly would skip
	// getLine's original refill branch at exactly this decoded byte offset.
	while (recordStart > static_cast<uint64_t>(mBufDataLen)) {
		if (bufferFinished())
			error_exit("igzip: cannot restore FASTQ record offset: " + mFilename);
		recordStart -= mBufDataLen;
		readToBuf();
	}
	mBufUsedLen = static_cast<int>(recordStart);
}

void FastqReader::getBytes(size_t& bytesRead, size_t& bytesTotal) {
	if(mZipped) {
		bytesRead = mGzipInputUsedBytes - mGzipState.avail_in;
	} else {
		bytesRead = ftell(mFile);//mFile.tellg();
	}
	// use another ifstream to not affect current reader
	ifstream is(mFilename);
	is.seekg (0, is.end);
	bytesTotal = is.tellg();
}

void FastqReader::clearLineBreaks(char* line) {

	// trim \n, \r or \r\n in the tail
	int readed = strlen(line);
	if(readed >=2 ){
		if(line[readed-1] == '\n' || line[readed-1] == '\r'){
			line[readed-1] = '\0';
			if(line[readed-2] == '\r')
				line[readed-2] = '\0';
		}
	}
}

bool FastqReader::eof() {
	return feof(mFile);//mFile.eof();
}


// candidate: first index in [end, len) holding '\r' or '\n', else len (exact replacement for
// the original byte-at-a-time scan loops; NEON on aarch64, scalar elsewhere).
static inline int fastp_find_eol(const char* buf, int end, int len) {
#if defined(__aarch64__)
    const uint8x16_t cr = vdupq_n_u8('\r'), lf = vdupq_n_u8('\n');
    while (end + 16 <= len) {
        uint8x16_t v = vld1q_u8((const uint8_t*)buf + end);
        uint8x16_t m = vorrq_u8(vceqq_u8(v, cr), vceqq_u8(v, lf));
        uint64_t bits = vget_lane_u64(vreinterpret_u64_u8(vshrn_n_u16(vreinterpretq_u16_u8(m), 4)), 0);
        if (bits)
            return end + (__builtin_ctzll(bits) >> 2);
        end += 16;
    }
#endif
    while (end < len && buf[end] != '\r' && buf[end] != '\n')
        end++;
    return end;
}

void FastqReader::getLine(string* line){
	int copied = 0;

	int start = mBufUsedLen;
	int end = start;

	end = fastp_find_eol(mFastqBuf, end, mBufDataLen);

	// this line well contained in this buf, or this is the last buf
	if(end < mBufDataLen || bufferFinished()) {
		int len = end - start;
		line->assign(mFastqBuf+start, len);

		// skip \n or \r
		end++;
		// handle \r\n
		if(end < mBufDataLen-1 && mFastqBuf[end-1]=='\r' && mFastqBuf[end] == '\n')
			end++;

		mBufUsedLen = end;

		return ;
	}

	// this line is not contained in this buf, we need to read new buf
	line->assign(mFastqBuf+start, mBufDataLen - start);

	while(true) {
		readToBuf();
		if (mReplayRequired)
			throw ReplayWithIsal{};   // a dirty chunk never reaches the candidate parser (caught in read())
		start = 0;
		end = 0;
		// handle the case that \r or \n in the start of buf
		if(line->empty()) {
			while(start < mBufDataLen && (mFastqBuf[start] == '\r' || mFastqBuf[start] == '\n'))
				start++;
			end = start;
		}
		end = fastp_find_eol(mFastqBuf, end, mBufDataLen);
		// this line well contained in this buf
		if(end < mBufDataLen || bufferFinished()) {
			int len = end - start;
			line->append(mFastqBuf+start, len);

			// skip \n or \r
			end++;
			// handle \r\n
			if(end < mBufDataLen-1 && mFastqBuf[end] == '\n')
				end++;

			mBufUsedLen = end;
			return;
		}
		// even this new buf is not enough, although impossible
		line->append(mFastqBuf+start, mBufDataLen);
	}

	return;
}

#if defined(__aarch64__)
// F27: bit i set iff p[i] is '\r' or '\n', for i in [0, 64)
static inline uint64_t fastp_eol_mask64(const uint8_t* p) {
    static const uint8_t W[16] = {1, 2, 4, 8, 16, 32, 64, 128, 1, 2, 4, 8, 16, 32, 64, 128};
    const uint8x16_t w = vld1q_u8(W), cr = vdupq_n_u8('\r'), lf = vdupq_n_u8('\n');
    uint8x16_t v0 = vld1q_u8(p), v1 = vld1q_u8(p + 16), v2 = vld1q_u8(p + 32), v3 = vld1q_u8(p + 48);
    v0 = vandq_u8(vorrq_u8(vceqq_u8(v0, cr), vceqq_u8(v0, lf)), w);
    v1 = vandq_u8(vorrq_u8(vceqq_u8(v1, cr), vceqq_u8(v1, lf)), w);
    v2 = vandq_u8(vorrq_u8(vceqq_u8(v2, cr), vceqq_u8(v2, lf)), w);
    v3 = vandq_u8(vorrq_u8(vceqq_u8(v3, cr), vceqq_u8(v3, lf)), w);
    uint8x16_t s = vpaddq_u8(vpaddq_u8(v0, v1), vpaddq_u8(v2, v3));
    s = vpaddq_u8(s, s);
    return vgetq_lane_u64(vreinterpretq_u64_u8(s), 0);
}
#endif

bool FastqReader::scanFast(char*& raw, size_t& rawLen, size_t& rawCap, uint32_t* rec){
	// the same conditions, in the same order, as the whole-record fast path in read(); nothing else is
	// consumed or changed when they fail
	const char* b = mFastqBuf;
	const int n = mBufDataLen;
	const int s0 = mBufUsedLen;
#if defined(__aarch64__)
	// F27: the first four '\r'/'\n' positions at or after s0, from 64-byte masks over [s0, n). b[s0] == '@' is not
	// an end of line, so e0 = fastp_find_eol(b, s0, n) and each next e_k = fastp_find_eol(b, e_{k-1} + 1, n) are the
	// successive set bits. All four lie below n when found inside whole 64-byte blocks; otherwise the unchanged
	// path below decides.
	if (s0 < n && b[s0] == '@') {
		int e[4], f = 0;
		for (int base = s0; f < 4 && base + 64 <= n; base += 64) {
			uint64_t m = fastp_eol_mask64((const uint8_t*)b + base);
			while (m && f < 4) { e[f++] = base + __builtin_ctzll(m); m &= m - 1; }
		}
		if (f == 4) {
			const int e0 = e[0], s1 = e0 + 1, e1 = e[1], s2 = e1 + 1, e2 = e[2], s3 = e2 + 1, e3 = e[3];
			if (b[e0] == '\n' && b[e1] == '\n' && b[e2] == '\n' && e2 > s2 && b[s2] == '+' && b[e3] == '\n' &&
			    e3 - s3 == e1 - s1) {
				const size_t len = (size_t)(e3 + 1 - s0);
				if (rawLen + len > rawCap) {
					size_t cap = rawCap ? rawCap : 1;
					while (cap < rawLen + len) cap *= 2;
					char* nb = (char*)realloc(raw, cap);
					if (!nb) { cerr << "out of memory" << endl; exit(-1); }
					raw = nb; rawCap = cap;
				}
				memcpy(raw + rawLen, b + s0, len);
				rec[0] = (uint32_t)rawLen;
				rec[1] = (uint32_t)(e0 - s0);
				rec[2] = (uint32_t)(e1 - s1);
				rec[3] = (uint32_t)(e2 - s2);
				rawLen += len;
				mBufUsedLen = e3 + 1;
				return true;
			}
			return false;
		}
	}
#endif
	if (s0 < n && b[s0] == '@') {
		const int e0 = fastp_find_eol(b, s0, n);
		if (e0 < n && b[e0] == '\n') {
			const int s1 = e0 + 1, e1 = fastp_find_eol(b, s1, n);
			if (e1 < n && b[e1] == '\n') {
				const int s2 = e1 + 1, e2 = fastp_find_eol(b, s2, n);
				if (e2 < n && b[e2] == '\n' && e2 > s2 && b[s2] == '+') {
					const int s3 = e2 + 1, e3 = fastp_find_eol(b, s3, n);
					if (e3 < n && b[e3] == '\n' && e3 - s3 == e1 - s1) {
						const size_t len = (size_t)(e3 + 1 - s0);
						if (rawLen + len > rawCap) {
							size_t cap = rawCap ? rawCap : 1;
							while (cap < rawLen + len) cap *= 2;
							char* nb = (char*)realloc(raw, cap);
							if (!nb) { cerr << "out of memory" << endl; exit(-1); }
							raw = nb; rawCap = cap;
						}
						memcpy(raw + rawLen, b + s0, len);
						rec[0] = (uint32_t)rawLen;
						rec[1] = (uint32_t)(e0 - s0);
						rec[2] = (uint32_t)(e1 - s1);
						rec[3] = (uint32_t)(e2 - s2);
						rawLen += len;
						mBufUsedLen = e3 + 1;
						return true;
					}
				}
			}
		}
	}
	return false;
}

Read* FastqReader::read(){
	if(mBufUsedLen >= mBufDataLen && bufferFinished()) {
		return NULL;
	}

	string* name;
	string* sequence;
	string* strand;
	string* quality;

	Read* readInPool = NULL;
	if(mReadPool)
		readInPool = mReadPool->getOne();

	if(readInPool) {
		name = readInPool->mName;
		sequence = readInPool->mSeq;
		strand = readInPool->mStrand;
		quality = readInPool->mQuality;
	} else {
		name = new string();
		sequence = new string();
		strand = new string();
		quality = new string();
	}

	// r7: keep the same private storage on retry, including a pooled Read. A
	// second pool lookup could change whether the constructor applies Phred64.
	bool parsed;
	const uint64_t recordStart = mChunkStart + min(mBufUsedLen, mBufDataLen);
	try {
		parsed = readFields(name, sequence, strand, quality);
	} catch (const ReplayWithIsal&) {
		switchToIsal(recordStart);
		parsed = readFields(name, sequence, strand, quality);
	}
	if (parsed)
		return readInPool ? readInPool : new Read(name, sequence, strand, quality, mPhred64);
	if (readInPool) {
		delete readInPool;
	} else {
		delete name;
		delete sequence;
		delete strand;
		delete quality;
	}
	return NULL;
}

bool FastqReader::readFields(string* name, string* sequence, string* strand, string* quality) {
	// candidate: whole-record fast path. When the record lies inside the current buffer, every line ends
	// with '\n' (no '\r' anywhere in it), the name starts with '@', the strand with '+', and quality and
	// sequence have equal length, this assigns exactly what the four getLine() calls and checks below
	// produce and leaves mBufUsedLen where they would. Anything else takes the unchanged path from the
	// same position (nothing has been consumed yet).
	{
		const char* b = mFastqBuf;
		const int n = mBufDataLen;
		const int s0 = mBufUsedLen;
		if (s0 < n && b[s0] == '@') {
			const int e0 = fastp_find_eol(b, s0, n);
			if (e0 < n && b[e0] == '\n') {
				const int s1 = e0 + 1, e1 = fastp_find_eol(b, s1, n);
				if (e1 < n && b[e1] == '\n') {
					const int s2 = e1 + 1, e2 = fastp_find_eol(b, s2, n);
					if (e2 < n && b[e2] == '\n' && e2 > s2 && b[s2] == '+') {
						const int s3 = e2 + 1, e3 = fastp_find_eol(b, s3, n);
						if (e3 < n && b[e3] == '\n' && e3 - s3 == e1 - s1) {
							name->assign(b + s0, e0 - s0);
							sequence->assign(b + s1, e1 - s1);
							strand->assign(b + s2, e2 - s2);
							quality->assign(b + s3, e3 - s3);
							mBufUsedLen = e3 + 1;
							return true;
						}
					}
				}
			}
		}
	}

	getLine(name);
	// name should start with @
	while((name->empty() && !(mBufUsedLen >= mBufDataLen && bufferFinished())) || (!name->empty() && (*name)[0]!='@')){
		getLine(name);
	}
	if(name->empty())
		return false;

	getLine(sequence);
	getLine(strand);
	getLine(quality);

	if (strand->empty() || (*strand)[0]!='+') {
		cerr << *name << endl;
		cerr << "Expected '+', got " << *strand << endl;
		cerr << "Your FASTQ may be invalid, please check the tail of your FASTQ file" << endl;
		return false;
	}

	if(quality->length() != sequence->length()) {
		cerr << "ERROR: sequence and quality have different length:" << endl;
		cerr << *name << endl;
		cerr << *sequence << endl;
		cerr << *strand << endl;
		cerr << *quality << endl;
		cerr << "Your FASTQ may be invalid, please check the tail of your FASTQ file" << endl;
		return false;
	}

	return true;
}

void FastqReader::close(){
	if (mFile){
		fclose(mFile);
		mFile = NULL;
	}
}

bool FastqReader::isZipFastq(string filename) {
	if (ends_with(filename, ".fastq.gz"))
		return true;
	else if (ends_with(filename, ".fq.gz"))
		return true;
	else if (ends_with(filename, ".fasta.gz"))
		return true;
	else if (ends_with(filename, ".fa.gz"))
		return true;
	else
		return false;
}

bool FastqReader::isFastq(string filename) {
	if (ends_with(filename, ".fastq"))
		return true;
	else if (ends_with(filename, ".fq"))
		return true;
	else if (ends_with(filename, ".fasta"))
		return true;
	else if (ends_with(filename, ".fa"))
		return true;
	else
		return false;
}

bool FastqReader::isZipped(){
	return mZipped;
}

bool FastqReader::test(){
	FastqReader reader1("testdata/R1.fq");
	FastqReader reader2("testdata/R1.fq");
	Read* r1 = NULL;
	Read* r2 = NULL;
	int i=0;
	while(true){
		i++;
		r1=reader1.read();
		r2=reader2.read();
		if(r1 == NULL || r2==NULL)
			break;
		r1->print();
		r2->print();
		delete r1;
		delete r2;
	}
	return true;
}

FastqReaderPair::FastqReaderPair(FastqReader* left, FastqReader* right){
	mLeft = left;
	mRight = right;
}

FastqReaderPair::FastqReaderPair(string leftName, string rightName, bool hasQuality, bool phred64, bool interleaved){
	mInterleaved = interleaved;
	mLeft = new FastqReader(leftName, hasQuality, phred64);
	if(mInterleaved)
		mRight = NULL;
	else
		mRight = new FastqReader(rightName, hasQuality, phred64);
}

FastqReaderPair::~FastqReaderPair(){
	if(mLeft){
		delete mLeft;
		mLeft = NULL;
	}
	if(mRight){
		delete mRight;
		mRight = NULL;
	}
}

void FastqReaderPair::read(ReadPair* pair){
	Read* l = mLeft->read();
	Read* r = NULL;
	if(mInterleaved)
		r = mLeft->read();
	else
		r = mRight->read();
	pair->setPair(l, r);
}
