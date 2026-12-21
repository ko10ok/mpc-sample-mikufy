#include "Readouts.h"
#include <cstdio>
#include <cmath>
int main(){
    Miku::StableReadout<2048> raw;raw.prepare(44100);for(int i=0;i<22050;++i)raw.push(.21f*sin(6.2831853f*220*i/44100));raw.analyze();std::printf("analysis %u p20=%g p21=%g p102=%g c=%d: ",raw.serial,raw.power[20],raw.power[21],raw.power[102],raw.candidates);for(int i=0;i<3;++i)std::printf("%.3f/%.5f ",raw.peakHz[i],raw.peakAmp[i]);std::puts("");
    for(float f:{220.f,261.6256f,440.f,880.f,1760.f}){Miku::StableReadout<2048> r;r.prepare(44100);for(int i=0;i<30000;++i)r.push(.21f*sin(6.2831853f*f*i/44100));std::printf("%g: ",f);for(auto& a:r.active)if(a.id)std::printf("%.3f/%.3f/h%d/m%d ",a.hz,a.confidence,a.hits,a.missing);std::puts("");}
    Miku::StableReadout<2048> s;s.prepare(44100);for(int i=0;i<44100;++i){float x=i/44100.f;s.push(.18f*sin(6.2831853f*220*x)+.08f*sin(6.2831853f*329.6276*x)+.04f*sin(6.2831853f*440*x));}std::puts("triad: ");for(auto& a:s.active)if(a.id)std::printf("%.3f/%.3f/h%d/m%d ",a.hz,a.confidence,a.hits,a.missing);std::puts("");
    for(int n=0;n<44100;++n)s.push(0.f);std::printf("rest count%d ",s.count);for(auto& a:s.active)if(a.id)std::printf("%.3f/%d/m%d ",a.hz,a.hits,a.missing);std::puts("");
}
