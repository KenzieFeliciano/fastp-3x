#include "processor.h"
#include "peprocessor.h"
#include "seprocessor.h"

Processor::Processor(Options* opt){
    mOptions = opt;
}


Processor::~Processor(){
}

bool Processor::process() {
    if(mOptions->isPaired()) {
        if (getenv("FASTP_DISABLE_Z1") == NULL) {
            // Z1: the processor's tables are released by the process exit (see main)
            PairEndProcessor* p = new PairEndProcessor(mOptions);
            p->process();
        } else {
            PairEndProcessor p(mOptions);
            p.process();
        }
    } else {
        SingleEndProcessor p(mOptions);
        p.process();
    }

    return true;
}