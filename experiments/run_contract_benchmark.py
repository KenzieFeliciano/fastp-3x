#!/usr/bin/env python3
"""Fail-closed, baseline-first development benchmarking under owner 2026-11-06 rules."""
from __future__ import annotations
import argparse
import copy
import csv
import ctypes
import gzip
import hashlib
import json
import os
from pathlib import Path
import platform
import random
import re
from decimal import Decimal
import statistics
import subprocess
import threading
import time

ROOT = Path(__file__).resolve().parents[1]


def digest(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(1<<20),b''): h.update(block)
    return h.hexdigest()


def write(path,obj):
    tmp=path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(obj,indent=2)+'\n');tmp.replace(path)


def gzip_evidence(path):
    h=hashlib.sha256();size=0;lines=0
    with path.open('rb') as header:
        if header.read(3)!=b'\x1f\x8b\x08':raise ValueError('Not a gzip/deflate member')
    # Reading through EOF validates CRC/trailer of every concatenated member.
    with gzip.open(path,'rb') as f:
        for block in iter(lambda:f.read(4<<20),b''):
            h.update(block);size+=len(block);lines+=block.count(b'\n')
    if lines%4: raise ValueError('FASTQ output line count is not divisible by four')
    compressed=path.stat().st_size
    return {'decompressed_sha256':h.hexdigest(),'decompressed_bytes':size,
            'compressed_bytes':compressed,'records':lines//4,
            'ratio_uncompressed_over_compressed':size/compressed if size else None,
            'fraction_compressed_over_uncompressed':compressed/size if size else None,
            'gzip_valid':True}


def typed_json(value):
    # Tag EVERY node so JSON numbers cannot masquerade as strings/objects.
    if value is None:return ['null']
    if isinstance(value,bool):return ['boolean',value]
    if isinstance(value,Decimal):return ['decimal',str(value)]
    if isinstance(value,int):return ['integer',str(value)]
    if isinstance(value,str):return ['string',value]
    if isinstance(value,list):return ['array',[typed_json(x) for x in value]]
    if isinstance(value,dict):return ['object',[[k,typed_json(value[k])] for k in sorted(value)]]
    raise TypeError(type(value))


def reject_constant(value):raise ValueError(f'Nonfinite JSON constant {value}')


def unique_object(pairs):
    result={}
    for key,value in pairs:
        if key in result:raise ValueError(f'Duplicate JSON key {key}')
        result[key]=value
    return result


def split_report(path):
    original=json.loads(path.read_text(),parse_float=Decimal,parse_constant=reject_constant,object_pairs_hook=unique_object); biological=copy.deepcopy(original)
    biological.pop('command',None)
    if set(biological.get('duplication',{})) != {'rate'}:
        raise ValueError('Unexpected duplication report shape; review required')
    rate=biological['duplication'].pop('rate')
    if isinstance(rate,bool) or not isinstance(rate,(Decimal,int)) or not Decimal(rate).is_finite() or not 0<=rate<=1:raise ValueError('Invalid duplication numeric type/value')
    return original,typed_json(biological),str(rate)


def html_evidence(path,original):
    text=path.read_text()
    if '<html' not in text.lower() or '</html>' not in text.lower():raise ValueError('Missing/incomplete HTML report')
    command=original.get('command')
    if command:text=text.replace(command,'COMMAND')
    text=re.sub(r'fastp 1\.3\.7, at \d{4}-\d{2}-\d{2}\s+\d{2}:\d{2}:\d{2}', 'fastp 1.3.7, at TIMESTAMP',text)
    text=re.sub(r'(<title>fastp report at )\d{4}-\d{2}-\d{2}\s+\d{2}:\d{2}:\d{2}', r'\1TIMESTAMP',text)
    # Exactly the declared duplication exception, including its presentation.
    text=re.sub(r"(duplication rate:</td><td class='col2'>)[^<]*(</td>)",r'\1DUPLICATION_RATE\2',text)
    text=re.sub(r'duplication rate \([-0-9.]+%\)', 'duplication rate (DUPLICATION_RATE)',text)
    return {'bytes':path.stat().st_size,'normalized_sha256':hashlib.sha256(text.encode()).hexdigest(),
            'normalization':['exact command','title/footer timestamp','duplication rate display only']}


def hardware(inputs,result):
    commands=[['sysctl','-n','machdep.cpu.brand_string','hw.physicalcpu','hw.logicalcpu','hw.memsize'],['pmset','-g','batt'],['pmset','-g','custom'],['system_profiler','SPNVMeDataType','-detailLevel','mini']]
    data={}
    for cmd in commands:
        done=subprocess.run(cmd,capture_output=True,text=True)
        data[' '.join(cmd)]={'exit':done.returncode,'stdout':done.stdout,'stderr':done.stderr}
    data['storage_devices']=[{'path':str(path),'st_dev':path.stat().st_dev} for path in inputs+[result]]
    data['power_on_AC']='AC Power' in data['pmset -g batt']['stdout']
    custom=data['pmset -g custom']['stdout']
    ac=custom.split('AC Power:',1)[-1] if 'AC Power:' in custom else ''
    low=re.search(r'lowpowermode\s+(\d+)',ac)
    data['AC_low_power_mode']=int(low.group(1)) if low else None
    return data


def verify_provenance(path,baseline,candidate):
    proof=json.loads(path.read_text());folder=path.parent
    if proof['baseline_binary_sha256']!=digest(baseline):raise ValueError('Baseline binary/provenance mismatch')
    if proof['source_commit']!='8a2397b6628ae14127efdb7566f67fc05f9aea56':raise ValueError('Wrong baseline commit')
    for name in ['baseline-source','current-source'] if candidate else ['baseline-source']:
        manifest=json.loads((folder/(name+'-sha256.json')).read_text())
        if digest(folder/(name+'-sha256.json'))!=proof[name.replace('-source','')+'_source_manifest_sha256']:raise ValueError('Source manifest hash mismatch')
        for relative,value in manifest.items():
            if digest(folder/name/relative)!=value:raise ValueError(f'Source mutation: {name}/{relative}')
    if candidate and proof['current_binary_sha256']!=digest(candidate):raise ValueError('Candidate binary/provenance mismatch')
    return {'compiler':proof['compiler'],'flags':proof['flags'],'libraries':proof['libraries'],
            'baseline_binary_sha256':proof['baseline_binary_sha256'],
            'baseline_source_manifest_sha256':proof['baseline_source_manifest_sha256']}


def monitor_threads(pid,stop,result):
    if platform.system()!='Darwin':
        while not stop.is_set():
            try:n=len(list(Path(f'/proc/{pid}/task').iterdir()))
            except FileNotFoundError:break
            result['samples']+=1;result['observed_peak']=max(result['observed_peak'],n)
            stop.wait(.02)
        return
    lib=ctypes.CDLL('/usr/lib/libproc.dylib')
    lib.proc_pidinfo.argtypes=[ctypes.c_int,ctypes.c_int,ctypes.c_uint64,ctypes.c_void_p,ctypes.c_int]
    buf=(ctypes.c_uint64*1024)()
    while not stop.is_set():
        n=lib.proc_pidinfo(pid,6,0,buf,ctypes.sizeof(buf))
        if n>0:
            result['samples']+=1;result['observed_peak']=max(result['observed_peak'],n//8)
        stop.wait(.02)


def guarded_monitor(pid,stop,result):
    try:monitor_threads(pid,stop,result)
    except BaseException as error:result['error']=repr(error)


def run(binary,inputs,directory,index,threads):
    directory.mkdir(parents=True,exist_ok=True)
    cmd=[str(binary),'-i',str(inputs[0]),'-I',str(inputs[1]),
         '-o',str(directory/'R1.fastq.gz'),'-O',str(directory/'R2.fastq.gz'),
         '-w',str(threads),'-z','4','-j',str(directory/f'report-{index}.json'),
         '-h',str(directory/f'report-{index}.html')]
    counts={'samples':0,'observed_peak':0};stop=threading.Event()
    shim=ROOT/'experiments/analysis'/('thread_audit.dylib' if platform.system()=='Darwin' else 'thread_audit.so')
    if not shim.is_file():raise ValueError('Thread lifecycle observer not built for this platform')
    environment=os.environ.copy()
    environment['DYLD_INSERT_LIBRARIES' if platform.system()=='Darwin' else 'LD_PRELOAD']=str(shim)
    environment['FASTP_THREAD_AUDIT_PATH']=str(directory/f'threads-{index}.json')
    with (directory/f'stdout-{index}.txt').open('w') as out,(directory/f'stderr-{index}.txt').open('w') as err:
        start=time.perf_counter();child=subprocess.Popen(cmd,stdout=out,stderr=err,env=environment)
        observer=threading.Thread(target=guarded_monitor,args=(child.pid,stop,counts));observer.start()
        try:
            _,status,usage=os.wait4(child.pid,0);elapsed=time.perf_counter()-start
            child.returncode=os.waitstatus_to_exitcode(status)
        except BaseException:
            child.terminate()
            _,status,usage=os.wait4(child.pid,0)
            child.returncode=os.waitstatus_to_exitcode(status)
            raise
        finally:
            stop.set();observer.join()
    record={'command':cmd,'seconds':elapsed,'exit_status':child.returncode,
            'peak_rss_bytes':usage.ru_maxrss*(1 if platform.system()=='Darwin' else 1024),
            'user_seconds':usage.ru_utime,'system_seconds':usage.ru_stime,'threads':counts}
    write(directory/f'run-{index}.json',record)
    if child.returncode:raise RuntimeError(f'child failed: {directory}, {index}')
    lifecycle=json.loads((directory/f'threads-{index}.json').read_text())
    record['thread_lifecycle']=lifecycle
    record['threads']['observed_peak']=max(counts['observed_peak'],lifecycle['logical_pthread_peak'])
    if lifecycle['creation_failures']:raise ValueError('pthread creation failed')
    if 'error' in counts:raise ValueError(counts['error'])
    original,bio,rate=split_report(directory/f'report-{index}.json')
    record.update({'biological_json_except_dup_rate':bio,'duplication_rate':rate,
                   'outputs':{mate:gzip_evidence(directory/f'{mate}.fastq.gz') for mate in ['R1','R2']},
                   'html':html_evidence(directory/f'report-{index}.html',original)})
    write(directory/f'run-{index}.json',record)
    print(f'{directory.name} {index}: {elapsed:.6f}s; duplication={rate}; OS threads observed={counts["observed_peak"]}',flush=True)
    return record


def check(record,reference,dup_range=None,size_limits=None,thread_cap=None):
    issues=[]
    if record['biological_json_except_dup_rate']!=reference['biological_json_except_dup_rate']:issues.append('biological JSON differs beyond dup rate')
    if record['html']['normalized_sha256']!=reference['html']['normalized_sha256']:issues.append('HTML biological/presentation content mismatch beyond explicit metadata/dup display')
    for mate,out in record['outputs'].items():
        ref=reference['outputs'][mate]
        for field in ['decompressed_sha256','decompressed_bytes','records']:
            if out[field]!=ref[field]:issues.append(f'{mate} {field} mismatch')
        if size_limits and out['compressed_bytes']>size_limits[mate]:issues.append(f'{mate} compression worse than frozen baseline minimum')
    if dup_range and not Decimal(dup_range[0])<=Decimal(record['duplication_rate'])<=Decimal(dup_range[1]):issues.append('duplication outside frozen baseline range')
    if thread_cap and record['threads']['observed_peak']>thread_cap:issues.append('thread cap exceeded')
    if record['threads']['samples']==0:issues.append('OS thread observation unavailable')
    return issues


def bootstrap(base,candidate):
    rng=random.Random(2702026);ratios=[]
    for _ in range(10000):
        indices=[rng.randrange(len(base)) for _ in base]
        ratios.append(statistics.median([base[i] for i in indices])/statistics.median([candidate[i] for i in indices]))
    ratios.sort()
    return {'method':'paired indices, ratio of medians, percentile interval','seed':2702026,'resamples':10000,
            'lower_95':ratios[249],'upper_95':ratios[9749]}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=['calibrate','compare']);p.add_argument('--baseline',type=Path,required=True)
    p.add_argument('--candidate',type=Path);p.add_argument('--accession',required=True)
    p.add_argument('--threads',type=int,choices=[1,8,12],required=True)
    p.add_argument('--result',type=Path,required=True);p.add_argument('--calibration',type=Path)
    p.add_argument('--build-provenance',type=Path,required=True)
    args=p.parse_args()
    with (ROOT/'benchmarks/manifest.tsv').open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
    row=next((r for r in rows if r['accession']==args.accession),None)
    if not row or row['role']!='development':p.error('Only manifest development accessions allowed; auditor owns certification held-outs')
    # Provisional short-insert coverage blocks NEW accession timings until validated.
    if args.accession!='ERR8052157':p.error('New dataset timing awaits recorded short-insert coverage confirmation and integrity validation')
    if args.mode=='compare' and (not args.candidate or not args.calibration):p.error('compare requires candidate and frozen calibration')
    baseline=args.baseline.resolve();candidate=args.candidate.resolve() if args.candidate else None
    inputs=[ROOT/f'data/real/{args.accession}/{args.accession}_{i}.fastq.gz' for i in [1,2]]
    artifacts={'baseline':baseline,'r1':inputs[0],'r2':inputs[1],'build_provenance':args.build_provenance.resolve()}
    if candidate:artifacts['candidate']=candidate
    source_identity=verify_provenance(args.build_provenance.resolve(),baseline,candidate)
    artifacts['contract']=ROOT/'BENCHMARK_CONTRACT.md'
    artifacts['runner']=Path(__file__).resolve()
    artifacts['manifest']=ROOT/'benchmarks/manifest.tsv'
    artifacts['thread_observer_source']=ROOT/'experiments/analysis/thread_audit.cpp'
    artifacts['thread_observer_binary']=ROOT/'experiments/analysis'/('thread_audit.dylib' if platform.system()=='Darwin' else 'thread_audit.so')
    if args.calibration:artifacts['calibration']=args.calibration.resolve()
    before={name:digest(path) for name,path in artifacts.items()}
    historical=json.loads((ROOT/'experiments/results/real-ERR8052157-8threads/summary.json').read_text())
    for name in ['r1','r2']:
        if before[name]!=historical['inputs'][name]['sha256']:raise ValueError('Input differs from archived verified full development run')
    result=args.result.resolve();result.mkdir(parents=True,exist_ok=False)
    identity={'accession':args.accession,'threads':args.threads,'compression':4,'hashes':before,
              'baseline_source_commit':'8a2397b6628ae14127efdb7566f67fc05f9aea56',
              'scenario':'B' if args.threads==12 else 'A',
              'platform':platform.platform(),'machine':platform.machine(),
              'thread_observation':'20ms OS polling plus pthread create-to-cleanup instrumentation; identical observer both sides; source audit for non-pthread/fork helpers required',
              'claim_eligible':False}
    identity['source_identity']=source_identity
    identity['environment']=hardware(inputs,result)
    if not identity['environment']['power_on_AC']:raise ValueError('Not on recorded AC power')
    if identity['environment']['AC_low_power_mode']!=0:raise ValueError('Low Power Mode is enabled or unverified')
    write(result/'identity.json',identity);records=[];frozen=None
    try:
        if args.mode=='calibrate':
            warm=run(baseline,inputs,result/'baseline','warmup',args.threads)
            for i in range(1,8):
                rec=run(baseline,inputs,result/'baseline',f'cal-{i:02d}',args.threads);records.append(rec);write(result/'records.json',records)
                issues=check(rec,warm)
                if issues:raise ValueError(issues)
            ranges=[str(min(Decimal(r['duplication_rate']) for r in records)),str(max(Decimal(r['duplication_rate']) for r in records))]
            limits={mate:min(r['outputs'][mate]['compressed_bytes'] for r in records) for mate in ['R1','R2']}
            frozen={**identity,'duplication_range':ranges,'compressed_byte_limits':limits,'reference':warm,
                    'recorded_before_candidate_execution':True,'candidate_historical_exposure':'older runs disclosed; no new candidate execution during this calibration',
                    'baseline_observed_peak_threads':max(r['threads']['observed_peak'] for r in records),
                    'thread_cap_from_unchanged_paired_source':args.threads+5,
                    'baseline_only_calibration_times':[r['seconds'] for r in records]}
            # Publish only after post-run identity verification below.
            pass
        else:
            if (args.calibration.parent/'failure.json').exists():raise ValueError('Failed calibration directory')
            frozen=json.loads(args.calibration.read_text())
            if frozen.get('status')!='complete':raise ValueError('Calibration incomplete')
            if digest(args.calibration)!=before['calibration']:raise ValueError('Calibration changed')
            if frozen['source_identity']!=source_identity:raise ValueError('Baseline build/compiler identity changed')
            if frozen['platform']!=identity['platform'] or frozen['machine']!=identity['machine']:raise ValueError('Host identity changed')
            for field in ['contract','runner','manifest','thread_observer_source','thread_observer_binary']:
                if frozen['hashes'][field]!=before[field]:raise ValueError(f'Calibration {field} version differs')
            if frozen['environment']['sysctl -n machdep.cpu.brand_string hw.physicalcpu hw.logicalcpu hw.memsize']!=identity['environment']['sysctl -n machdep.cpu.brand_string hw.physicalcpu hw.logicalcpu hw.memsize']:raise ValueError('Hardware changed')
            if frozen['environment']['storage_devices']!=identity['environment']['storage_devices']:
                # Result directories differ, but their devices must remain equal.
                if [x['st_dev'] for x in frozen['environment']['storage_devices']] != [x['st_dev'] for x in identity['environment']['storage_devices']]:raise ValueError('Storage devices changed')
            if frozen['threads']!=args.threads or frozen['accession']!=args.accession:raise ValueError('Calibration identity mismatch')
            for name in ['baseline','r1','r2']:
                if frozen['hashes'][name]!=before[name]:raise ValueError(f'calibration {name} changed')
            warm=run(baseline,inputs,result/'baseline','warmup',args.threads)
            gate=lambda rec,candidate=False:check(rec,frozen['reference'],frozen['duplication_range'],frozen['compressed_byte_limits'] if candidate else None,frozen['baseline_observed_peak_threads'] if candidate else frozen['thread_cap_from_unchanged_paired_source'])
            if gate(warm):raise ValueError({'baseline_warmup':gate(warm)})
            timings={'baseline':[],'candidate':[]};candidate_rates=[]
            for i in range(1,8):
                order=['baseline','candidate'] if i%2 else ['candidate','baseline']
                for name in order:
                    rec=run(baseline if name=='baseline' else candidate,inputs,result/name,f'pair-{i:02d}',args.threads)
                    rec.update({'version':name,'repetition':i});records.append(rec);write(result/'records.json',records)
                    issues=gate(rec,candidate=name=='candidate')
                    if issues:raise ValueError({'version':name,'repetition':i,'issues':issues})
                    timings[name].append(rec['seconds'])
                    if name=='candidate':candidate_rates.append(rec['duplication_rate'])
            summary={'timings':timings,'speedup':statistics.median(timings['baseline'])/statistics.median(timings['candidate']),
                     'spread':{k:{'median':statistics.median(v),'sample_sd':statistics.stdev(v),'sample_variance':statistics.variance(v),'min':min(v),'max':max(v)} for k,v in timings.items()},
                     'uncertainty':bootstrap(timings['baseline'],timings['candidate']),
                     'candidate_duplication_deterministic':len(set(candidate_rates))==1,
                     'claim_eligible':False,'reason':'Development comparison; independent reproduction, other data/scenarios and both platforms required'}
            write(result/'summary.json',summary)
            if not summary['candidate_duplication_deterministic']:raise ValueError('candidate duplication nondeterministic; no certification')
        after={name:digest(path) for name,path in artifacts.items()};write(result/'final_hashes.json',after)
        if after!=before:raise ValueError('artifacts mutated during measurement')
        verify_provenance(args.build_provenance.resolve(),baseline,candidate)
        if args.mode=='calibrate':
            frozen['status']='complete'
            write(result/'calibration.json',frozen)
        write(result/'complete.json',{'status':'complete','claim_eligible':False})
    except BaseException as error:
        write(result/'failure.json',{'type':type(error).__name__,'reason':str(error),'claim_eligible':False})
        write(result/'failure_hashes.json',{name:digest(path) if path.exists() else None for name,path in artifacts.items()})
        if (result/'calibration.json').exists():(result/'calibration.json').unlink()
        raise


if __name__=='__main__':main()
