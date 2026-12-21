#include "PitchBank.h"
#include <cstdio>
#include <cmath>
int main(){
    for(float f:{55.f,110.f,220.f,261.6256f,440.f,659.2551f,880.f,1760.f}){
        mify::HarmonicBank<2048>t;t.prepare(44100);for(int n=0;n<26470;++n)t.push(.15f*std::sin(mify::kTurn*f*n/44100)+.045f*std::sin(mify::kTurn*2*f*n/44100)+.018f*std::sin(mify::kTurn*3*f*n/44100));
        std::printf("f%g ",f);for(auto&x:t.live)if(x.id)std::printf("%g(%.3f)",x.hz,x.confidence);std::puts("");
    }
    mify::HarmonicBank<2048> t;t.prepare(44100);for(int n=0;n<44100;++n){float s=.2f*std::sin(mify::kTurn*220.f*n/44100)+.12f*std::sin(mify::kTurn*440.f*n/44100)+.06f*std::sin(mify::kTurn*660.f*n/44100);if(n>22050)s+=.18f*std::sin(mify::kTurn*329.6276f*n/44100);t.push(s);}std::puts("mixed");for(auto&x:t.live)if(x.id)std::printf("%g(%.3f)",x.hz,x.confidence);
    mify::HarmonicBank<2048> a;a.prepare(44100);for(int n=0;n<44100;++n)a.push(n<16000?0.f:.15f*std::sin(mify::kTurn*220.f*n/44100));std::printf("\nafter rest:%d\n",a.count);
}
