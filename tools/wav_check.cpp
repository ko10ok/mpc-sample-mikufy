#include <cstdio>
#include <cmath>
#include "mpc_resources.h"
#include "dsp/wav.h"
int main()
{
    ::dsp::WavData w;
    std::string p = mpc::contentPath("Voice/vowel_01.wav");
    bool ok = ::dsp::loadWav(p, w);
    std::printf("ok=%d sr=%g ch=%d n=%zu sizes:", (int)ok, w.sampleRate, (int)w.channels.size(), (size_t)w.numFrames());
    for (const auto& x: w.channels) std::printf(" %zu",x.size());
    std::printf("\n");
    if (ok) std::printf("first=%.8f %.8f %.8f %.8f last=%.8f.\n", w.channels[0][0], w.channels[1][0], w.channels[2][0], w.channels[3][0], w.channels[0].back());
    std::vector<uint8_t> raw; mpc::readFile(p,raw);
    size_t start=0; for(size_t i=0;i+4<raw.size();i++) if(raw[i]=='d' && raw[i+1]=='a' && raw[i+2]=='t' && raw[i+3]=='a'){start=i;break;}
    bool same=true; for(size_t i=0;i<8192;i++) for(int c=0;c<4;c++) {int16_t s=int16_t(raw[start+10+(i*4+c)*2])+int16_t(uint16_t(raw[start+11+(i*4+c)*2])<<8);if(std::fabs(w.channels[c][i]-s/32768.0f)>1e-6f)same=false;}
    std::printf("raw start=%zu len=%zu header len=%u same=%d numframes=%zu channels %zu %zu\n",start,raw.size(),unsigned(raw[40])|unsigned(raw[41])<<8|unsigned(raw[42])<<16|unsigned(raw[43])<<24,int(same),w.numFrames(),w.channels[0].size(),w.channels[1].size());
}
