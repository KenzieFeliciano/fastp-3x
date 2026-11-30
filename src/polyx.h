#ifndef POLY_X_H
#define POLY_X_H

#include <stdio.h>
#include <stdlib.h>
#include <string>
#include "overlapanalysis.h"
#include "filterresult.h"
#include "options.h"

using namespace std;

class PolyX{
public:
    PolyX();
    ~PolyX();

    static void trimPolyG(Read* r1, Read* r2, FilterResult* fr, int compareReq);
    static void trimPolyG(Read* r1, FilterResult* fr, int compareReq);
    // F2: the length trimPolyG() leaves for a read whose sequence is data[0..rlen) (rlen when it trims nothing)
    static int polyGTrimmedLen(const char* data, int rlen, int compareReq);
    static void trimPolyX(Read* r1, Read* r2, FilterResult* fr, int compareReq);
    static void trimPolyX(Read* r1, FilterResult* fr, int compareReq);
    static bool test();


};


#endif