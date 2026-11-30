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

#ifndef FASTQ_READER_H
#define FASTQ_READER_H

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include "read.h"
#include "common.h"
#include <iostream>
#include <fstream>
#include <isa-l/igzip_lib.h>
#include <zlib.h>
#include <thread>
#include <mutex>
#include <condition_variable>
#include <deque>
#include <vector>
#include "readpool.h"

class BgzfMtReader;

class FastqReader{
public:
	// baselineInflate: always use the unchanged ISA-L reader (evaluator readers, whose byte counts feed --split)
	FastqReader(string filename, bool hasQuality = true, bool phred64=false, int bgzfThreadBudget=0, bool baselineInflate=false, bool evalSmall=false);
	~FastqReader();
	static void memReport();   // F16: FASTP_DEBUG_MEM summary to stderr
	bool isZipped();

	void getBytes(size_t& bytesRead, size_t& bytesTotal);

	//this function is not thread-safe
	//do not call read() of a same FastqReader object from different threads concurrently
	Read* read();
	// P1 (worker-side parsing): if the next record would take read()'s whole-record fast path, append its
	// raw text (all four lines with their '\n') to raw[rawLen..], growing raw/rawCap with realloc, store
	// {offset in raw, name length, sequence length, strand length} in rec[0..3], consume it exactly as
	// read() would, and return true. Otherwise consume nothing and return false (call read()).
	bool scanFast(char*& raw, size_t& rawLen, size_t& rawCap, uint32_t* rec);
	bool eof();
	bool hasNoLineBreakAtEnd();
	// candidate: decompress on a dedicated thread with the same fast decoder; returns false if not applicable
	bool startAsyncInflate();
	void setReadPool(ReadPool* rp);

public:
	static bool isZipFastq(string filename);
	static bool isFastq(string filename);
	static bool test();

private:
	void init();
	void close();
	void getLine(string* line);
	bool readFields(string* name, string* sequence, string* strand, string* quality);
	void clearLineBreaks(char* line);
	void readToBuf();
	void readToBufIgzip();
	bool bufferFinished();

private:
	string mFilename;
	struct isal_gzip_header mGzipHeader;
	struct inflate_state mGzipState;
	unsigned char *mGzipInputBuffer;
	unsigned char *mGzipOutputBuffer;
	size_t mGzipInputBufferSize;
	size_t mGzipOutputBufferSize;
	size_t mGzipInputUsedBytes;
	FILE* mFile;
	bool mZipped;
	char* mFastqBuf;
	int mBufDataLen;
	int mBufUsedLen;
	bool mStdinMode;
	bool mHasNoLineBreakAtEnd;
	long mCounter;
	bool mHasQuality;
	bool mPhred64;
    ReadPool* mReadPool;
    BgzfMtReader* mBgzfReader;
    int mBgzfThreadBudget;
    // candidate: zlib-ng streaming inflate (faster than ISA-L on aarch64)
    z_stream mZ;
    bool mUseZlib;
    struct FastInflate* mFi;   // candidate: streaming inflater (fastinflate.cpp); NULL = zlib-ng
    bool mBaselineInflate;
    void initIsal();
    // r7 late line-ending compatibility (../../2026-11-11-late-line-endings/reader-fix.patch)
    bool chunkNeedsBaselineReader() const;
    void switchToIsal(uint64_t recordStart);
    bool mGuardLineEndings = false;
    bool mReplayRequired = false;
    bool mPreviousEndedLf = true; // a leading LF at byte zero is an empty line
    uint64_t mChunkStart = 0;
    bool mZMemberDone;
    // candidate: asynchronous inflate pipeline
    struct AsyncChunk { char* buf; int len; bool finished; };
    void asyncProducer();
    void stopAsyncInflate();
    int inflateChunkZlib(char* out, bool* finished);
    bool mAsync;
    bool mAsyncFinished;
    bool mAsyncStop;
    bool mAsyncProducerDone;
    char* mOrigFastqBuf;
    bool mAsyncEndParked = false;   // F16: no chunk left; mFastqBuf parked on the original buffer
    std::thread* mAsyncThread;
    std::mutex mAsyncMtx;
    std::condition_variable mAsyncCV;
    std::deque<AsyncChunk> mAsyncQueue;
    std::vector<char*> mAsyncFree;
    std::vector<char*> mAsyncAll;

};

class FastqReaderPair{
public:
	FastqReaderPair(FastqReader* left, FastqReader* right);
	FastqReaderPair(string leftName, string rightName, bool hasQuality = true, bool phred64 = false, bool interleaved = false);
	~FastqReaderPair();
	void read(ReadPair* pair);
	bool eof();
public:
	FastqReader* mLeft;
	FastqReader* mRight;
	bool mInterleaved;
};

#endif
