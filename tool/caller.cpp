#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <stdexcept>
#include <vector>
#include <omp.h>
using namespace std;
constexpr int SZ=4096;
struct Seq {
    string name;
    vector<int> s[2];
    vector<float> rbsc[2];
    double gc;
    int bin=0;
};
struct Gene {
    // Coordinates are zero-based, half-open, on the oriented strand.
    int a=0,b=0,st=0,stop=0;
    bool partial=false,open=false,weak=false;
    double score=0,raw=0,startscore=0;
};
struct Model {
    array<array<double,SZ>,3> logp;
    double bg[64];
    array<array<array<double,64>,3>,29> localLog;
    double gc=0.5;
    int code=0;
    long trained=0;
    double startAdjust[3]={};
};
static double prior[3][64];
static double codoncounts[64];
static const string amino="KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF";
static double penalty=6.0, lengthbonus=.012, rbsmult=1.0, smoothness=20.0, overlapcost=.30, overlapfrac=.45, adjacency=0;
static int overlaplimit=60, minimumlength=90;
static double weakpenalty=15, startlearn=1, rescuepenalty=20;
static array<array<array<array<double,64>,3>,29>,3> generic_grid;
static int codon(const vector<int>&s,int p) {
    if(p<0||p+2>=(int)s.size()||s[p]>3||s[p+1]>3||s[p+2]>3)return -1;
    return s[p]*16+s[p+1]*4+s[p+2];
}
static bool isstop(int c,int code) {
    return c==48 || (c==50&&code!=2) || (c==56&&code!=1);
}
static int starttype(int c) {
    return c==14?0:c==46?1:c==62?2:-1;
}
static vector<Seq> readfasta(const string& path) {
    ifstream f(path);
    if(!f)throw runtime_error("cannot open FASTA");
    vector<Seq> v;
    string l;
    while(getline(f,l)) {
        if(l.empty())continue;
        if(l[0]=='>') {
            v.push_back({});
            auto e=l.find_first_of(" \t\r",1);
            v.back().name=l.substr(1,e==string::npos?e:e-1);
        }
        else if(!v.empty()) {
            for(char c:l) {
                int x=-1;
                switch(c) {
                    case 'a':case 'A':x=0;
                    break;
                    case 'c':case 'C':x=1;
                    break;
                    case 'g':case 'G':x=2;
                    break;
                    case 't':case 'T':case 'u':case 'U':x=3;
                    break;
                    default:if(c>' ')x=4;
                }
                if(x>=0)v.back().s[0].push_back(x);
            }
        }
    }
    for(auto&q:v) {
        q.s[1]=q.s[0];
        reverse(q.s[1].begin(),q.s[1].end());
        long gc=0,n=0;
        for(int&x:q.s[1])if(x<4)x=3-x;
        for(int x:q.s[0])if(x<4) {
            gc+=x==1||x==2;
            n++;
        }
        q.gc=n?double(gc)/n:.5;
    }
    return v;
}
static vector<Gene> orfs(const Seq&q,int code,int minlen=90) {
    vector<Gene>g;
    int n=q.s[0].size();
    for(int st=0;st<2;st++) {
        auto&s=q.s[st];
        for(int f=0;f<3;f++) {
            int begin=f;
            bool edge=true;
            for(int p=f;p+2<n;p+=3) {
                int c=codon(s,p);
                bool end=isstop(c,code)||c<0;
                if(!end)continue;
                int e=p+3;
                if(c<0)e=p;
                int a=begin;
                while(a<e-3&&starttype(codon(s,a))<0)a+=3;
                if(edge)a=begin;
                if(e-a>=minlen) {
                    Gene z;
                    z.a=a;
                    z.b=e;
                    z.st=st;
                    z.stop=p;
                    z.partial=edge;
                    z.open=c<0;
                    g.push_back(z);
                }
                begin=p+3;
                edge=c<0;
            }
            int e=n-(n-f)%3;
            int a=begin;
            while(a<e-3&&starttype(codon(s,a))<0)a+=3;
            if(edge)a=begin;
            if(e-a>=minlen) {
                Gene z;
                z.a=a;
                z.b=e;
                z.st=st;
                z.stop=e;
                z.partial=edge;
                z.open=true;
                g.push_back(z);
            }
        }
    }
    return g;
}
static pair<int,int> coords(const Gene&g,int n) {
    return g.st?make_pair(n-g.b,n-g.a):make_pair(g.a,g.b);
}
// Weighted interval scheduling with penalized short overlaps and operon adjacency.
static vector<int> chain(const vector<Gene>&g,int n) {
    int k=g.size();
    vector<int>order(k),left(k),right(k);
    iota(order.begin(),order.end(),0);
    for(int i=0;i<k;i++) {
        auto p=coords(g[i],n);
        left[i]=p.first;
        right[i]=p.second;
    }
    sort(order.begin(),order.end(),[&](int a,int b) {
        return right[a]!=right[b]?right[a]<right[b]:left[a]<left[b];
    });
    vector<double>dp(k),pref(k);
    vector<int>prev(k,-1),best(k,-1);
    vector<int>ends;
    for(int i:order)ends.push_back(right[i]);
    for(int t=0;t<k;t++) {
        int i=order[t],x=left[i];
        int j=upper_bound(ends.begin(),ends.begin()+t,x)-ends.begin()-1;
        double val=j>=0?pref[j]:0;
        int from=j>=0?best[j]:-1;
        for(int u=lower_bound(ends.begin(),ends.begin()+t,x-100)-ends.begin();u<t&&ends[u]<=x+overlaplimit;u++) {
            int h=order[u],over=right[h]-x;
            if(over>0&&(over>overlaplimit||over>=min(right[h]-left[h],right[i]-left[i])*overlapfrac))continue;
            if(g[i].st==g[h].st&&g[i].stop==g[h].stop)continue;
            double penalty=max(0,over-4)*overlapcost;
            if(g[i].st!=g[h].st)penalty+=max(0,over-15)*.10;
            double bonus=0;
            if(g[i].st==g[h].st) {
                int gap=-over;
                if(gap>=-10&&gap<=15)bonus=adjacency;
                else if(gap>=-30&&gap<=50)bonus=adjacency*.5;
            }
            double z=dp[u]-penalty+bonus;
            if(z>val) {
                val=z;
                from=u;
            }
        }
        dp[t]=val+g[i].score;
        prev[t]=from;
        if(t&&pref[t-1]>dp[t]) {
            pref[t]=pref[t-1];
            best[t]=best[t-1];
        }
        else {
            pref[t]=dp[t];
            best[t]=t;
        }
        if(pref[t]<0) {
            pref[t]=0;
            best[t]=-1;
        }
    }
    vector<int>sel;
    if(k) {
        int t=best.back();
        while(t>=0) {
            sel.push_back(order[t]);
            t=prev[t];
        }
    }
    return sel;
}
// Transfer the development codon prior to a chosen GC composition.
static array<double,64> codon_distribution(double target,int code) {
    // GC tilt changes synonymous usage faster than amino-acid composition.
    array<double,64> cp;
    double aaavg[64],gcc[64];
    double sumcounts=0;
    for(int c=0;c<64;c++) {
        gcc[c]=((c>>4)==1||(c>>4)==2)+(((c>>2)&3)==1||((c>>2)&3)==2)+((c&3)==1||(c&3)==2);
        sumcounts+=codoncounts[c];
    }
    for(int c=0;c<64;c++) {
        double x=0,y=0;
        for(int d=0;d<64;d++)if(amino[c]==amino[d]) {
            x+=codoncounts[d]*gcc[d];
            y+=codoncounts[d];
        }
        aaavg[c]=y?x/y:1;
    }
    double lo=-10,hi=10;
    for(int it=0;it<50;it++) {
        double lam=(lo+hi)/2,x=0,y=0;
        for(int c=0;c<64;c++) {
            double count=codoncounts[c];
            if((c==56&&code==1)||(c==50&&code==2))count=sumcounts*.012;
            if(isstop(c,code))count=0;
            cp[c]=count*exp(lam*(gcc[c]-.8*aaavg[c]));
            x+=cp[c]*gcc[c];
            y+=cp[c];
        }
        if(x/(3*y)<target)lo=lam;
        else hi=lam;
    }
    double cpsum=accumulate(cp.begin(),cp.end(),0.0);
    for(double&x:cp)x/=cpsum;
    return cp;
}
static array<array<double,64>,3> generic_distribution(double target,int code) {
    auto cp=codon_distribution(target,code);
    double first[4]={},second[16]={};
    for(int c=0;c<64;c++){first[c>>4]+=cp[c];second[c>>2]+=cp[c];}
    array<array<double,64>,3> result;
    for(int ctx=0;ctx<16;ctx++)for(int b=0;b<4;b++){
        result[0][ctx*4+b]=first[b];
        result[1][ctx*4+b]=second[(ctx&3)*4+b]/max(1e-12,first[ctx&3]);
        result[2][ctx*4+b]=cp[ctx*4+b]/max(1e-12,second[ctx]);
    }
    return result;
}
// Estimate separate context probabilities in the three coding phases.
static Model fit(const vector<Seq>&seqs,int bin,const vector<vector<Gene>>&genes,const vector<vector<int>>&selected,int code,bool initial=false) {
    Model m;
    m.code=code;
    double bgcount[64]={};
    array<array<double,SZ>,3> cnt{};
    array<array<double,1024>,3> tot{};
    long nt=0,ngc=0;
    double starts[3]={71.7,17.7,10.6};
    for(int k=0;k<(int)seqs.size();k++) {
        auto&q=seqs[k];
        if(bin>=0&&q.bin!=bin)continue;
        for(int st=0;st<2;st++) {
            int word=0,nv=0;
            for(int b:q.s[st]) {
                if(b>3) {
                    nv=0;
                    word=0;
                    continue;
                }
                word=((word<<2)|b)&63;
                nv++;
                if(nv>=3)bgcount[word]++;
                if(st==0) {
                    nt++;
                    ngc+=(b==1||b==2);
                }
            }
        }
        if(initial)continue;
        for(int ix:selected[k]) {
            auto&g=genes[k][ix];
            auto&s=q.s[g.st];
            int typ=starttype(codon(s,g.a));
            if(!g.partial&&typ>=0)starts[typ]++;
            int word=0,nv=0;
            for(int p=g.a;p<g.b-(g.open?0:3);p++) {
                int b=s[p];
                if(b>3) {
                    nv=0;
                    word=0;
                    continue;
                }
                int ph=(p-g.a)%3;
                word=((word<<2)|b)&4095;
                nv++;
                if(nv>=6) {
                    cnt[ph][word]++;
                    tot[ph][word>>2]++;
                }
                m.trained++;
            }
        }
    }
    double startsum=starts[0]+starts[1]+starts[2];
    double sf[3]={.717,.177,.106};
    for(int j=0;j<3;j++)m.startAdjust[j]=log((starts[j]/startsum)/sf[j]);
    m.gc=nt?double(ngc)/nt:.5;
    for(int x=0;x<16;x++) {
        double t=0;
        for(int b=0;b<4;b++)t+=bgcount[x*4+b]+1;
        for(int b=0;b<4;b++)m.bg[x*4+b]=(bgcount[x*4+b]+1)/t;
    }
    auto generic=generic_distribution(m.gc,code);
    // An ORF-local composition fallback can seed atypical coding islands.
    double baseline=clamp(m.gc,.001,.999);
    for(int gi=0;gi<29;gi++){
        double target=.15+.025*gi;
        double odds=target*(1-baseline)/(baseline*(1-target));
        for(int ctx=0;ctx<16;ctx++){
            double adjusted[4],sum=0;
            for(int b=0;b<4;b++){adjusted[b]=m.bg[ctx*4+b]*((b==1||b==2)?odds:1);sum+=adjusted[b];}
            for(int ph=0;ph<3;ph++)for(int b=0;b<4;b++)m.localLog[gi][ph][ctx*4+b]=log(max(1e-12,generic_grid[code][gi][ph][ctx*4+b]))-log(adjusted[b]/sum);
        }
    }
    // Hierarchical phase-specific Markov model, backed by transferred development odds.
    for(int ph=0;ph<3;ph++) {
        double c2[64]={};
        for(int w=0;w<4096;w++)c2[w&63]+=cnt[ph][w];
        double smooth=smoothness;
        for(int ctx=0;ctx<1024;ctx++) {
            int x2=ctx&15;
            double pri[4],ps=0;
            for(int b=0;b<4;b++) {
                double mix=clamp((m.gc-.32)/.13,0.0,1.0);
                double original=m.bg[x2*4+b]*prior[ph][x2*4+b];
                pri[b]=(1-mix)*original+mix*max(1e-5,generic[ph][x2*4+b]);
                if(ph==2&&isstop(x2*4+b,code))pri[b]=1e-10;
                ps+=pri[b];
            }
            double t2=0;
            for(int b=0;b<4;b++)t2+=c2[x2*4+b];
            // Long contexts back off to their shorter suffixes.
            for(int b=0;b<4;b++) {
                double p2=(c2[x2*4+b]+60*pri[b]/ps)/(t2+60);
                double p=p2;
                for(int k=3;k<=5;k++) {
                    int context=ctx&((1<<(2*k))-1);
                    double co=0,to=0;
                    for(int high=0;high<(1<<(2*(5-k)));high++) {
                        int full=(high<<(2*k))|context;
                        co+=cnt[ph][full*4+b];
                        to+=tot[ph][full];
                    }
                    p=(co+smooth*p)/(to+smooth);
                }
                int w=ctx*4+b;
                m.logp[ph][w]=log(max(1e-12,p)/m.bg[x2*4+b]);
            }
        }
    }
    return m;
}
static double rbs(const vector<int>&s,int a) {
    // broad purine-rich ribosome-binding signal
    double best=0;
    for(int gap=4;gap<=14;gap++) {
        int end=a-gap;
        if(end<4)continue;
        double val=0;
        static const string motifs[]={"AGGAGG","GGAG","GAGG","AGGA","GGGG"};
        for(auto&m:motifs) {
            int p=end-(int)m.size();
            if(p<0)continue;
            int match=0;
            for(int j=0;j<(int)m.size();j++) {
                int b=m[j]=='A'?0:2;
                match+=s[p+j]==b;
            }
            if(match==(int)m.size())val=max(val,m.size()>=6?4.0:m=="GGGG"?1.0:2.5);
            else if(m.size()==6&&match==5)val=max(val,1.5);
        }
        best=max(best,val-(abs(gap-7)*.08));
    }
    return best;
}
// Prefix sums make evaluating every potential start linear in total ORF length.
static vector<Gene> scoregenes(const Seq&q,const vector<Gene>&orf,const Model&m,bool seed=false) {
    vector<Gene>out;
    int n=q.s[0].size();
    vector<double>pref[2][3];
    for(int st=0;st<2;st++) {
        auto&s=q.s[st];
        for(int f=0;f<3;f++)pref[st][f].assign(n+1,0);
        int w=0,nv=0;
        for(int p=0;p<n;p++) {
            if(s[p]>3) {
                w=0;
                nv=0;
            }
            else {
                w=((w<<2)|s[p])&4095;
                nv++;
            }
            for(int f=0;f<3;f++) {
                double v=nv>=6?m.logp[(p-f+3)%3][w]:0;
                pref[st][f][p+1]=pref[st][f][p]+v;
            }
        }
    }
    for(auto g:orf) {
        auto&s=q.s[g.st];
        int e=g.b-(g.open?0:3);
        int f=g.a%3;
        auto&P=pref[g.st][f];
        vector<double> local;
        if(!seed&&rescuepenalty<1e6){
            int ngc=0;for(int p=g.a;p<e;p++)ngc+=s[p]==1||s[p]==2;
            double gc=double(ngc)/max(1,e-g.a);
            if(abs(gc-m.gc)>.05){
                int gi=clamp(int(lround((gc-.15)/.025)),0,28);
                local.assign(e-g.a+1,0);
                for(int p=g.a;p<e;p++){
                    double value=p>=g.a+2?m.localLog[gi][(p-g.a)%3][codon(s,p-2)]:0;
                    local[p-g.a+1]=local[p-g.a]+value;
                }
            }
        }
        vector<Gene>opts;
        for(int a=g.a;a<=e-60;a+=3) {
            int typ=starttype(codon(s,a));
            bool partial=g.partial&&a==g.a;
            if(typ<0&&!partial)continue;
            int len=g.b-a;
            double raw=P[e]-P[min(e,a+5)];
            if(!local.empty()){
                double localraw=local[e-g.a]-local[min(e,a+5)-g.a];
                if(localraw>.025*(e-a))raw=max(raw,localraw-rescuepenalty);
            }
            double start=partial?0:(typ==0?1.4:typ==1?.0:-.5)+rbsmult*q.rbsc[g.st][a]+(partial?0:startlearn*m.startAdjust[typ]);
            double score=raw+len*lengthbonus+start-penalty-(g.weak?weakpenalty:0);
            if(seed)score=raw+len*.018-7.0-(g.weak?weakpenalty:0);
            Gene z=g;
            z.a=a;
            z.partial=partial;
            z.score=score;
            z.raw=raw;
            z.startscore=start;
            if(len<minimumlength&&!partial)continue;
            opts.push_back(z);
        }
        if(opts.empty())continue;
        sort(opts.begin(),opts.end(),[](const Gene&a,const Gene&b) {
            return a.score>b.score;
        });
        int count=0;
        vector<int>loc;
        for(auto&z:opts) {
            bool near=false;
            for(int a:loc)if(abs(a-z.a)<18)near=true;
            if(near)continue;
            out.push_back(z);
            loc.push_back(z.a);
            if(++count>=4)break;
        }
    }
    return out;
}
// Restrict weak short antisense calls inside strongly unidirectional small genomes.
static vector<int> filtershadows(const Seq&q,vector<Gene>&g,vector<int> selected) {
    int n=q.s[0].size();
    bool changed=false;
    for(int ix:selected) {
        auto&z=g[ix];
        int len=z.b-z.a;
        if(len>=300||z.raw>=15||z.partial||q.rbsc[z.st][z.a]>=2)continue;
        auto c=coords(z,n);
        double same=0,other=0;
        for(int j:selected) {
            if(j==ix)continue;
            auto&h=g[j];
            if(h.raw<20||h.b-h.a<300)continue;
            auto t=coords(h,n);
            int overlap=min(t.second,c.second+3000)-max(t.first,c.first-3000);
            if(overlap>0) {
                if(h.st==z.st)same+=overlap;
                else other+=overlap;
            }
        }
        if(other>1500&&other>10*(same+1)) {
            z.score-=12;
            changed=true;
        }
    }
    return changed?chain(g,n):selected;
}
// Long-ORF growth only proposes a code; a trained-model comparison confirms it.
static int detectcode(const vector<Seq>&v,int bin) {
    double total[3]={},big[3]={};
    long nt=0;
    for(auto&q:v)if(bin<0||q.bin==bin) {
        nt+=q.s[0].size();
        for(int code=0;code<3;code++) {
            auto g=orfs(q,code,600);
            for(auto&z:g) {
                int l=z.b-z.a;
                if(z.open||z.partial)continue;
                if(l>=900)total[code]+=l;
                if(l>=1500)big[code]+=l;
            }
        }
    }
    double ratio1=(total[1]+big[1]+1000)/(total[0]+big[0]+1000),ratio2=(total[2]+big[2]+1000)/(total[0]+big[0]+1000);
    int code=0;
    if(nt>=20000&&ratio1>1.55&&ratio1>ratio2*1.25)code=1;
    if(nt>=20000&&ratio2>1.55&&ratio2>ratio1*1.25)code=2;
    if(getenv("GC_CODE"))code=atoi(getenv("GC_CODE"));
    cerr<<"bin "<<bin<<" bases "<<nt<<" code "<<code<<" gains "<<ratio1<<","<<ratio2<<"\n";
    return code;
}
static int refinecode(const vector<Seq>&seqs,int bin,int proposed) {
    if(!proposed)return 0;
    double objectives[3]={};
    double coverage[3]={};
    for(int code: {0,proposed}) {
        vector<vector<Gene>>o(seqs.size()),g(seqs.size());
        vector<vector<int>>sel(seqs.size());
        Model m=fit(seqs,bin,g,sel,code,true);
        for(int k=0;k<(int)seqs.size();k++)if(bin<0||seqs[k].bin==bin)o[k]=orfs(seqs[k],code,75);
        for(int iter=0;iter<3;iter++) {
#pragma omp parallel for schedule(dynamic)
            for(int k=0;k<(int)seqs.size();k++)if(bin<0||seqs[k].bin==bin) {
                g[k]=scoregenes(seqs[k],o[k],m,iter==0);
                sel[k]=chain(g[k],seqs[k].s[0].size());
            }
            m=fit(seqs,bin,g,sel,code);
        }
        for(int k=0;k<(int)seqs.size();k++)if(bin<0||seqs[k].bin==bin)for(int ix:sel[k]) {
            objectives[code]+=g[k][ix].score;
            coverage[code]+=g[k][ix].b-g[k][ix].a;
        }
    }
    cerr<<"code comparison "<<bin<<" standard "<<objectives[0]<<" alt "<<objectives[proposed]<<" coverage "<<coverage[0]<<","<<coverage[proposed]<<"\n";
    return objectives[proposed]>objectives[0]+max(50.0,abs(objectives[0])*.02)?proposed:0;
}
int main(int argc,char**argv) {
    if(argc<6)return 2;
    try {
        if(getenv("GC_PENALTY"))penalty=atof(getenv("GC_PENALTY"));
        if(getenv("GC_LENGTH"))lengthbonus=atof(getenv("GC_LENGTH"));
        if(getenv("GC_RBS"))rbsmult=atof(getenv("GC_RBS"));
        omp_set_num_threads(max(1,atoi(argv[3])));
        ifstream pf(argv[4]);
        for(auto&row:prior)for(double&x:row)if(!(pf>>x))x=1;
        ifstream cfile(argv[5]);
        for(double&x:codoncounts)if(!(cfile>>x))x=1;
        for(int code=0;code<3;code++)for(int gi=0;gi<29;gi++)generic_grid[code][gi]=generic_distribution(.15+.025*gi,code);
        auto seqs=readfasta(argv[1]);
#pragma omp parallel for schedule(dynamic)
        for(int k=0;k<(int)seqs.size();k++)for(int st=0;st<2;st++) {
            auto&q=seqs[k];
            int n=q.s[st].size();
            q.rbsc[st].assign(n,0);
            for(int p=0;p+2<n;p++)if(starttype(codon(q.s[st],p))>=0)q.rbsc[st][p]=rbs(q.s[st],p);
        }
        long total=0;
        int maxlen=0;
        for(auto&q:seqs) {
            total+=q.s[0].size();
            maxlen=max(maxlen,(int)q.s[0].size());
        }
        if(total<250000) {
            penalty=2;
            lengthbonus=.035;
            smoothness=100;
            overlaplimit=100;
            overlapfrac=.70;
            overlapcost=.20;
        }
        else {
            penalty=maxlen<2500?6:10;
            adjacency=1;
        }
        if(getenv("GC_PENALTY"))penalty=atof(getenv("GC_PENALTY"));
        if(getenv("GC_LENGTH"))lengthbonus=atof(getenv("GC_LENGTH"));
        if(getenv("GC_SMOOTH"))smoothness=atof(getenv("GC_SMOOTH"));
        if(getenv("GC_OVERLAP"))overlaplimit=atoi(getenv("GC_OVERLAP"));
        if(getenv("GC_OVERFRAC"))overlapfrac=atof(getenv("GC_OVERFRAC"));
        if(getenv("GC_OVERCOST"))overlapcost=atof(getenv("GC_OVERCOST"));
        if(getenv("GC_ADJ"))adjacency=atof(getenv("GC_ADJ"));
        if(getenv("GC_MINLEN"))minimumlength=atoi(getenv("GC_MINLEN"));
        if(getenv("GC_WEAK"))weakpenalty=atof(getenv("GC_WEAK"));
        if(getenv("GC_STARTLEARN"))startlearn=atof(getenv("GC_STARTLEARN"));
        if(getenv("GC_RESCUE"))rescuepenalty=atof(getenv("GC_RESCUE"));
        double mingc=1,maxgc=0,gcmean=0,gcvar=0;
        for(auto&q:seqs) {
            gcmean+=q.gc*q.s[0].size();
            if(q.s[0].size()>=20000) {
                mingc=min(mingc,q.gc);
                maxgc=max(maxgc,q.gc);
            }
        }
        gcmean/=max(1L,total);
        for(auto&q:seqs)gcvar+=(q.gc-gcmean)*(q.gc-gcmean)*q.s[0].size();
        gcvar/=max(1L,total);
        bool fragmented=seqs.size()>20&&maxlen<100000&&total>300000;
        bool diverse_contigs=seqs.size()>1&&total-maxlen>30000&&maxgc-mingc>.07;
        bool mixed=fragmented||diverse_contigs;
        bool common_code=!fragmented||gcvar<.0009;
        int bins=mixed?7:1;
        vector<long>sizes(bins);
        for(auto&q:seqs) {
            q.bin=mixed?clamp(int((q.gc-.2)/.08),0,bins-1):0;
            sizes[q.bin]+=q.s[0].size();
        }
        if(mixed) {
            for(auto&q:seqs)if(sizes[q.bin]<30000) {
                int best=q.bin;
                for(int b=0;b<bins;b++)if(sizes[b]>=30000&&abs(b-q.bin)<abs(best-q.bin)+100*(sizes[best]<30000))best=b;
                q.bin=best;
            }
        }
        vector<int>codes(bins);
        if(common_code&&bins>1) {
            int code=refinecode(seqs,-1,detectcode(seqs,-1));
            fill(codes.begin(),codes.end(),code);
        }
        else for(int b=0;b<bins;b++)codes[b]=refinecode(seqs,b,detectcode(seqs,b));
        vector<vector<Gene>>orfg(seqs.size()),g(seqs.size());
        vector<vector<int>>sel(seqs.size());
        vector<Model>models(bins);
        for(int b=0;b<bins;b++)models[b]=fit(seqs,b,g,sel,codes[b],true);
#pragma omp parallel for schedule(dynamic)
        for(int k=0;k<(int)seqs.size();k++) {
            orfg[k]=orfs(seqs[k],codes[seqs[k].bin],75);
            if(codes[seqs[k].bin]==2) {
                auto weak=orfs(seqs[k],0,75);
                for(auto&z:weak)if(!z.open&&codon(seqs[k].s[z.st],z.stop)==50) {
                    z.weak=true;
                    orfg[k].push_back(z);
                }
            }
        }
        vector<array<int,5>> previous_signature;
        int iters=getenv("GC_ITERS")?max(1,atoi(getenv("GC_ITERS"))):8;
        for(int iter=0;iter<iters;iter++) {
#pragma omp parallel for schedule(dynamic)
            for(int k=0;k<(int)seqs.size();k++) {
                g[k]=scoregenes(seqs[k],orfg[k],models[seqs[k].bin],iter==0);
                sel[k]=chain(g[k],seqs[k].s[0].size());
            }
            vector<array<int,5>> signature;
            for(int k=0;k<(int)seqs.size();k++)for(int ix:sel[k]) {
                auto&z=g[k][ix];
                signature.push_back({k,z.a,z.b,z.st,int(z.partial)*2+int(z.open)});
            }
            sort(signature.begin(),signature.end());
            if(iter>=2&&signature==previous_signature)break;
            previous_signature=move(signature);
            for(int b=0;b<bins;b++)models[b]=fit(seqs,b,g,sel,codes[b]);
        }
        if(total<250000&&(!getenv("GC_SHADOW")||atoi(getenv("GC_SHADOW"))!=0)) {
            for(int k=0;k<(int)seqs.size();k++)sel[k]=filtershadows(seqs[k],g[k],sel[k]);
        }
        long closed=0;
        for(int k=0;k<(int)seqs.size();k++)for(int ix:sel[k])closed+=!g[k][ix].open;
        bool output_open=false;
        if(!closed) {
            int bestk=-1,besti=-1;
            double best=-1e300;
            for(int k=0;k<(int)seqs.size();k++)for(int ix=0;ix<(int)g[k].size();ix++)if(!g[k][ix].open&&g[k][ix].score>best) {
                best=g[k][ix].score;
                bestk=k;
                besti=ix;
            }
            if(bestk>=0)sel[bestk].push_back(besti);
            else {
                output_open=true;
                int bestk=-1,besti=-1;
                double best=-1e300;
                for(int k=0;k<(int)seqs.size();k++)for(int ix=0;ix<(int)g[k].size();ix++)if(g[k][ix].score>best) {
                    best=g[k][ix].score;
                    bestk=k;
                    besti=ix;
                }
                if(bestk>=0) {
                    if(find(sel[bestk].begin(),sel[bestk].end(),besti)==sel[bestk].end())sel[bestk].push_back(besti);
                }
                else for(int k=0;k<(int)seqs.size();k++)if(seqs[k].s[0].size()>=3) {
                    Gene z;
                    z.a=0;
                    z.b=seqs[k].s[0].size()/3*3;
                    z.st=0;
                    z.open=true;
                    z.partial=true;
                    g[k].push_back(z);
                    sel[k].push_back(g[k].size()-1);
                    break;
                }
            }
        }
        if(getenv("GC_DEBUG")) {
            ofstream d(getenv("GC_DEBUG"));
            d<<"contig left right strand score raw startscore selected partial open stop\n";
            for(int k=0;k<(int)seqs.size();k++) {
                vector<int>yes(g[k].size());
                for(int ix:sel[k])yes[ix]=1;
                for(int ix=0;ix<(int)g[k].size();ix++) {
                    auto&z=g[k][ix];
                    auto p=coords(z,seqs[k].s[0].size());
                    d<<seqs[k].name<<' '<<p.first+1<<' '<<p.second<<' '<<(z.st?'-':'+')<<' '<<z.score<<' '<<z.raw<<' '<<z.startscore<<' '<<yes[ix]<<' '<<z.partial<<' '<<z.open<<' '<<z.stop<<'\n';
                }
            }
        }
        ofstream out(argv[2]);
        if(!out)throw runtime_error("cannot create GFF3 output");
        out<<"##gff-version 3\n";
        long id=0;
        for(int k=0;k<(int)seqs.size();k++) {
            auto&q=seqs[k];
            vector<Gene> chosen;
            for(int ix:sel[k])chosen.push_back(g[k][ix]);
            sort(chosen.begin(),chosen.end(),[&](const Gene&a,const Gene&b) {
                return coords(a,q.s[0].size())<coords(b,q.s[0].size());
            });
            for(auto&z:chosen) {
                if(z.open&&!output_open)continue;
                auto p=coords(z,q.s[0].size());
                out<<q.name<<"\tgenecaller\tCDS\t"<<p.first+1<<'\t'<<p.second<<'\t'<<z.score<<'\t'<<(z.st?'-':'+')<<"\t0\tID=gene"<<++id<<";partial="<<z.partial<<z.open<<";stop_model="<<(codes[q.bin]==1?"TGA_sense":codes[q.bin]==2?"TAG_sense":"standard")<<"\n";
            }
        }
        out.flush();
        if(!out)throw runtime_error("GFF3 output write failed");
        cerr<<"predicted "<<id<<" CDS in "<<total<<" bases\n";
        return 0;
    }
    catch(exception&e) {
        cerr<<e.what()<<'\n';
        return 1;
    }
}
