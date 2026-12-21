#include "Readouts.h"
#include <cstdio>
#include <random>
int main(){
    for(int kind=0;kind<3;++kind){
        Miku::StableReadout<2048> t;t.prepare(44100);std::mt19937 rng(81);std::uniform_real_distribution<float> u(-1,1);
        for(int i=0;i<44100;++i){float x=.30f*sin(6.2831853f*220*i/44100);if(kind==1)x=u(rng)*.25f;if(kind==2)x=0;t.push(x);}
        std::printf("kind %d active %d: ",kind,t.count);for(auto& a:t.active)if(a.id)std::printf("%.1f ",a.hz);std::puts("");
    }
}
