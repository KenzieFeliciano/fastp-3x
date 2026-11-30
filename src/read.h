#ifndef READ_H
#define READ_H

#include <stdio.h>
#include <stdlib.h>
#include <string>
#include <iostream>
#include <fstream>
#include "sequence.h"
#include <vector>
#include <cstdint>

using namespace std;

class Read{
public:
	Read(string* name, string* seq, string* strand, string* quality, bool phred64=false);
    Read(const char* name, const char* seq, const char* strand, const char* quality, bool phred64=false);
    ~Read();
	void print();
    void printFile(ofstream& file);
    Read* reverseComplement();
    string firstIndex();
    string lastIndex();
    // default is Q20
    int lowQualCount(int qual=20);
    int length() { return (int)mSeq->length(); }
    string toString();
    string toStringWithTag(const char* tag);
    void appendToString(string* target);
    void appendToStringWithTag(string* target, const char* tag);
    void resize(int len);
    void convertPhred64To33();
    void trimFront(int len);
    bool fixMGI();

public:
    static bool test();

private:


public:
	string* mName;
	string* mSeq;
	string* mStrand;
	string* mQuality;
};

class ReadPair{
public:
    ReadPair();
    ~ReadPair();
    void setPair(Read* left, Read* right);
    bool eof();

    // merge a pair, without consideration of seq error caused false INDEL
    Read* fastMerge();
public:
    Read* mLeft;
    Read* mRight;

public:
    static bool test();
};

struct ReadPack {
    Read** data;
    int count;
    size_t bytes = 0;   // candidate: FASTQ bytes of the pack's records (0 = unknown); only sizes output buffers
    // P1 (worker-side parsing): data[i] == NULL means record i is the raw text at raw + recs[4i] with
    // name/sequence/strand lengths recs[4i+1..3] (quality length == sequence length); the worker builds it
    char* raw = NULL;
    size_t rawCap = 0;
    uint32_t* recs = NULL;
};

typedef struct ReadPack ReadPack;

#endif