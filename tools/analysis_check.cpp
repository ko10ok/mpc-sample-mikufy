// Development measurement of the original vowel source and FFT census. Not part of the binary.
#include "mpc_plugin.h"
#include "FFTCensus.h"
#include "VowelBank.h"
#include <cmath>
#include <cstdio>

int main()
{
    miku::Spectrum s; s.prepare(44100.0f);
    const float hz[5]={261.63f,329.63f,392.00f,523.25f,659.25f};
    const float amp[5]={1,1,1,.42f,.3f};
    for (int notes=1; notes<=5; ++notes) {
        s.reset();
        for(int i=0; i<2048*9; ++i) {
            float l=0,r=0;
            for(int k=0;k<notes;k++) {
                const float ph=.1f*k;
                l+=.21f*amp[k]*(std::sin(2*3.141592654f*hz[k]*i/44100+ph)+.30f*std::sin(4*3.141592654f*hz[k]*i/44100+ph));
                r+=.21f*amp[k]*std::sin(2*3.141592654f*hz[k]*i/44100);
            }
            s.push(l,r);
        }
        std::printf("census %d notes -> %d tracked: ",notes,s.active());
        for(int j=0;j<s.active();++j)std::printf(" %.2f(%.2f)",s.tracks()[j].note,s.tracks()[j].confidence);
        std::printf("\n");
    }
    std::printf("content present=%d\n",int(mpc::detail::fileExists(mpc::contentPath("Voice/vowel_01.wav"))));
    miku::Vowel v; v.load(); v.prepare(1.0f,false);
    if (!v.loaded) { std::printf("FAIL assets not found: %s\n",mpc::contentFolder().c_str()); return 1; }
    if (v.loaded) std::printf("loaded, check1=%d\n",int(v.lookup(0,0,25,0.25f)!=-99.f));
    std::printf("assets=%d voices=%d pitch_levels=34 formants=4\n",int(v.loaded),miku::Vowel::kSlots);
    for (float note : {36.f,53.f,60.f,64.f,69.f,72.f,76.f,84.f}) {
        const float f0=440.0f*std::exp2((note-69.0f)/12.0f);
        double power=0,energy=0;
        float max=0;
        const int n=8192;
        const int slot=miku::Vowel::match(note);
        for (int i=0; i<n; ++i) {
            float x = 0;
            for (int part=0;part<4;++part) x+=.61f*((1.f-part*.13f)*v.atom(slot,slot,part,25,1.0f,(f0/44100.0f)*static_cast<float>(i)/8192.0f+part*.00023f));
            max=std::max(max,std::abs(x)); energy+=x*x;
            power+=double(x)*std::sin(2*3.141592654*f0*i/44100);
        }
        std::printf("outputnote %.0f (%g Hz) sinusoid fit %.3g%% of energy rms %.4f peak %.4f\n",note,f0,200*power*power/(energy*n)*100,std::sqrt(energy/n),max);
        std::fflush(stdout);
    }
    return 0;
}
