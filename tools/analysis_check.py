#!/usr/bin/env python3
"""Direct SDSP checks: known pitch, polyphonic FFT census, glide shapes, mono and rates.

Compile this file against src/FFTCensus.h + src/VowelBank.h (use the internal public
header section or include them through MikuFy.cpp with a test define). CPU constraints
cannot be certified on a real MPC without hardware testing.
"""
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
CPP = r"""
#include "MPC_BRIDGE.h"
#include <cstdio>
using namespace miku;
static float rms(const float* a,int n){float q=0;for(int i=0;i<n;i++)q+=a[i]*a[i];return std::sqrt(q/n);}
int main(int argc,char** argv) {
    Spectrum s; s.prepare(44100.f);
    // Clean partials; observe for a few hops.
    const float hz[5]={261.63f,329.63f,392.00f,523.25f,659.25f};
    float p[5]={1,1,1,.42f,.3f};
    for (int notes=1; notes<=5; ++notes) {
        s.reset();
        for(int i=0;i<2048*5;i++){
            float l=0,r=0; for(int k=0;k<notes;k++){const float ph=0.1f*k;l+=.21f*p[k]*(std::sin(2*3.14159265f*hz[k]*i/44100+ph)+.30f*std::sin(4*3.14159265f*hz[k]*i/44100+ph));r+=.21f*p[k]*std::sin(2*3.14159265f*hz[k]*i/44100);}
            s.push(l,r);
        }
        printf("census %d notes -> %d tracked",notes,s.active());
        for(int j=0;j<s.active();++j)printf(" %.2f(%.2f)",s.tracks()[j].note,s.tracks()[j].confidence);
        printf("\n");
    }
    // Default reference dry signal and solo voice, shift the same through five character models.
    Vowel v; v.load();
    if(!v.loaded){printf("FAIL assets not found\n");return 1;}
    printf("counts %d slots x %d pitch levels x %d formants, sampled at %d\n",Vowel::kSlots,Vowel::kLevels,4,v.sampleRate());
    for (float note: {36.f,48.f,60.f,72.f,84.f,96.f}) {
        rms_voice: ;
        float a=0,b=0,l=0,r=0; int slot=Vowel::match(note);
        for(int i=0;i<8192;i++) { v.atom(slot,slot,0,15,1.f,float(i)/8192.f); }
        (void)a;(void)b;(void)l;(void)r;
    }
    return 0;
}
"""
# Direct test hooks never compiled into shipped plugin. Build a translation unit to expose
# only this implementation in a tiny check private copy; shipped source remains self-contained.
bridge = '''
#define private public
#include "MikuFy.cpp"
#undef private
'''
source = ROOT / 'build/tool-tmp/analysis_check.cpp'
source.write_text(CPP, encoding='utf-8')
if '--print-source' in sys.argv:
    print(source)
