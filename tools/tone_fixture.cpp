// Known-fundamental test signal (float WAVE) for SDK host_sim. MIT.
// Usage: tone_fixture <out.wav> [plain]
// Default: A-minor triad, held D4 with vibrato, an E4 with 250-cent legato bend, then pure A4.
// Also includes short, high-frequency inharmonic bursts to test low-level consonant behavior.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

static void le32(FILE* f, uint32_t v) { for(int j=0;j<4;++j) std::fputc((v>>(8*j))&255,f); }
static void le16(FILE* f, uint16_t v) { for(int j=0;j<2;++j) std::fputc((v>>(8*j))&255,f); }

int main(int argc, char** argv)
{
    if (argc < 2) return 2;
    const bool plain = argc > 2 && argv[2][0] == 'p';
    const int sr = 44100, n = (plain ? 3 : 7) * sr;
    const double notes[] = {57,60,64,62,64,69};
    double phases[] = {0,0,0,0};
    FILE* f = std::fopen(argv[1], "wb");
    if (!f) return 1;
    const size_t count = size_t(n) * 2;
    std::fwrite("RIFF",1,4,f); le32(f,uint32_t(36+count*4)); std::fwrite("WAVE",1,4,f);
    std::fwrite("fmt ",1,4,f); le32(f,16); le16(f,3); le16(f,2); le32(f,sr); le32(f,sr*8); le16(f,8); le16(f,32);
    std::fwrite("data",1,4,f); le32(f,uint32_t(count*4));
    const double loop[6] = {57.0*.03,60.03,64.0,62.,64.,69.};
    for (int i = 0; i < n; ++i) {
        const double t = double(i)/sr; const int beat = std::min(plain ? 0 : 5, int(t));
        const double u = t - beat;
        double l = 0, r = 0;
        if (plain || beat == 5) {
            double env = .69 * std::pow(std::sin(M_PI*std::clamp(u / (2.2 + beat),0.0,1.0)),.36);
            double f0 = 440*std::exp2(((plain || t < 6.0 || t >= 6.8 ? 57.0 : 69.0)-69)/12.0);
            l = env * std::sin(6.2831853*f0*t); r = l;
        } else {
            const int first = beat == 3 ? 1 : 0;
            const int last = beat == 3 ? 5 : 1;
            for (int v = first; v < last; ++v) {
                double mod = 0;
                const double vstart = first ? 2.975 : 0.0;
                if (v == 1 && t >= vstart && t < 3.0) mod = 2.5*std::pow((t-vstart)/.025,3.0);
                if (v == 1 && t >= .995 && t < 1.006) mod = .025*std::sin(M_PI*(t-.995)/.011);
                if (v == 1 && beat == 3) mod += .115*std::sin(6.2831853*5.3*u)*std::min(1.0,u/.17);
                double f0 = 440*std::exp2((notes[v]-69+mod)/12.0);
                const double k = double(v-first); phases[v] = std::fmod(phases[v]+f0/sr,1.0);
                const double env=std::min(1.0,(t+0.003)/.014)*std::min(1.0,(double(beat+1)-t)/.012)*.20;
                const double sig=std::sin(6.2831853*phases[v])+.29*std::sin(12.56637*phases[v]+k*.41)+.06*std::sin(18.84956*phases[v]);
                l+=env*sig; r+=env*(.95*sig+.042*std::sin(12.56637*phases[v])+.024*std::sin(6.2831853*phases[v]));
            }
            if (beat != 3 && u < .068) {
                double noise = (i%31<15?1.0:-1.0)*.023*std::exp(-u*63.0);
                l+=noise; r+=.87*noise;
            }
        }
        float frame[]={float(l),float(r)}; std::fwrite(frame,4,2,f);
    }
    std::fclose(f);
    return 0;
}
