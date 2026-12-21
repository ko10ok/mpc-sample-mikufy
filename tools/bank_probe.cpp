#include "mpc_plugin.h"
#include "MikuFyVoices.h"
int main()
{
    std::string path=mpc::contentPath("Voice/vowel_01.wav");
    std::vector<uint8_t> raw; bool got=mpc::readFile(path,raw);
    std::printf("content %s pathCharacters=%zu read=%d bytes=%zu\n",mpc::contentFolder().c_str(),path.size(),int(got),raw.size());
    mify::VoiceBank b; std::printf("zeroValid=%d\n",int(b.validate()));
    b.load(); std::printf("loaded=%d valid=%d stored=%zu\n",int(b.available),int(b.validate()),b.data.size());
    std::printf("sample %g %g %g\n",b.read(0,25,.5f),b.read(0,25,.4f),b.data[25*8193+4096]);
    int bad=0, firstBad=-1; float minRms=10, maxPeak=0;
    for(int a=0; a<mify::kVowelCount*mify::kVoiceLevels*4; ++a) {
        const float* p=b.data.data()+size_t(a)*(mify::kVoiceLoop+1); float e=0, peak=0;
        for(int j=0;j<mify::kVoiceLoop;++j) { float x=p[j]; if(!std::isfinite(x)) ++bad; e+=x*x; peak=std::max(peak,std::abs(x)); }
        if(e<1.e-5f || peak>.9f) { if(firstBad<0)firstBad=a; ++bad; }
        minRms=std::min(minRms,e); maxPeak=std::max(maxPeak,peak);
    }
    std::printf("bad=%d first=%d minimumE=%g peak=%g\n",bad,firstBad,minRms,maxPeak);
    return 0;
}
