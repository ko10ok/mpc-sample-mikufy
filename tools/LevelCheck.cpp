// Diagnostic passthrough only; not included in the plugin or its output folder.
#include "mpc_plugin.h"
class Passthrough final:public mpc::Plugin{
public:
    Passthrough():mpc::Plugin(Info()){}
    void prepare(double,int)override{}
    void process(mpc::ProcessContext&c)override{for(int i=0;i<c.numFrames;++i)for(int ch=0;ch<c.numOutputs;++ch)c.outputs[ch][i]=ch<c.numInputs&&c.inputs[ch]?c.inputs[ch][i]:0.f;}
private:
    static mpc::PluginInfo Info(){mpc::PluginInfo p;p.name="Miku-fy";p.vendor="ko10ok";p.uniqueId=MPC_FOURCC('K','B','C','k');p.numInputs=2;p.numOutputs=2;return p;}
};
MPC_PLUGIN_ENTRY(Passthrough)
