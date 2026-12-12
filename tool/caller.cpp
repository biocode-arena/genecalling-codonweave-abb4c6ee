#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <stdexcept>
#include <unordered_set>
#include <vector>
#include <omp.h>
// CodonWeave: original input-trained CDS inference. No reference-sequence lookup.
using namespace std;
static double param(const char* s,double d){const char* v=getenv(s);return v?atof(v):d;}
static inline int codon(const vector<unsigned char>& s,int i){return (i<0 || i+2>=(int)s.size() || s[i]>3 || s[i+1]>3 || s[i+2]>3)?-1:(s[i]*16+s[i+1]*4+s[i+2]);}
static inline int revcod(int x){return ((3-(x&3))<<4)|((3-((x>>2)&3))<<2)|(3-(x>>4));}
static inline bool stop(int x,int code){return x==48 || (x==50&&code!=2) || (x==56&&code!=1);}
static inline bool canonical(int x){return x==14||x==46||x==62;}
static inline bool start(int x){return canonical(x)||x==12||x==13||x==15||x==30;}
static vector<float> rbs_profile(const vector<unsigned char>&s,const vector<signed char>&tri);
static array<double,64> generic{};
struct Contig{string name;vector<unsigned char> s[2];vector<signed char> tri[2];vector<float> rb[2];double gc;};
// Coordinates inside a strand are zero-based, half-open. v includes the stop.
// Gene.l/r are the corresponding half-open coordinates on the input contig.
struct Orf{int dir,u,v;bool p5,p3;vector<int> starts;};
struct Gene{int l,r,dir,u,v,oid;bool p5,p3;double score=0,coding=0,init=0,generic=0;int len()const{return r-l;}};
// A codon Markov chain is compared with the five competing reading frames.
// Positive and background counts have equal expected total weight.
struct Model{
 array<double,64> c{},b{},lc{},lg{},starts{},sw{};double rpos=0,rposn=0,rneg=0,rnegn=0,rweight=1;array<double,4096> h{},bh{},lh{};double nt=0;
 void add(const Contig&ct,const Gene&g,double wt=1){
  if(!g.p5){int x=ct.tri[g.dir][g.u];if(x>=0)starts[x]+=wt;rpos+=wt*(ct.rb[g.dir][g.u]>3);rposn+=wt;}for(int i=g.u+30;i+60<g.v;i+=3)if(canonical(ct.tri[g.dir][i])){rneg+=wt*(ct.rb[g.dir][i]>3);rnegn+=wt;}int a=g.u+3,z=g.v-(g.p3?0:3);if(z-a>240){a+=15;z-=15;}
  for(int i=a;i+2<z;i++){
   int x=ct.tri[g.dir][i];if(x<0)continue;
   bool pos=(i-g.u)%3==0;
   if(pos)c[x]+=wt;else b[x]+=.2*wt;
   b[revcod(x)]+=.2*wt;
   if(i+5<z){int y=ct.tri[g.dir][i+3];if(y<0)continue;int k=x*64+y;
    if(pos)h[k]+=wt;else bh[k]+=.2*wt;
    bh[revcod(y)*64+revcod(x)]+=.2*wt;
   }
  }nt+=wt*(z-a);
 }
 void merge(const Model&m,double w){for(int x=0;x<64;x++){c[x]+=w*m.c[x];b[x]+=w*m.b[x];starts[x]+=w*m.starts[x];}for(int x=0;x<4096;x++){h[x]+=w*m.h[x];bh[x]+=w*m.bh[x];}nt+=w*m.nt;rpos+=w*m.rpos;rposn+=w*m.rposn;rneg+=w*m.rneg;rnegn+=w*m.rnegn;}
 // Interpolate sparse dicodons toward single-codon probabilities. The small
 // development prior regularizes codons; it does not contain genome sequences.
 void finish(int code){
  double sc=accumulate(c.begin(),c.end(),0.),sb=accumulate(b.begin(),b.end(),0.);
  if(sc<1){for(int x=0;x<64;x++){c[x]=1;b[x]=1;}sc=sb=64;}
  array<double,64>pc{},pb{},hc{},hb{},gp{};
  double gnorm=0;for(int x=0;x<64;x++){pb[x]=(b[x]+1)/(sb+64);gp[x]=stop(x,code)?0:pb[x]*exp(generic[x]);gnorm+=gp[x];}
  double gpwt=param("CW_GENERIC",1500);
  for(int x=0;x<64;x++){
   pb[x]=(b[x]+1)/(sb+64);
   pc[x]=(c[x]+8*pb[x]+gpwt*gp[x]/gnorm)/(sc+8+gpwt);
   if(stop(x,code))pc[x]=1e-8;
   lc[x]=log(pc[x]/pb[x]);lg[x]=generic[x]-log(gnorm);
   for(int y=0;y<64;y++){hc[x]+=h[x*64+y];hb[x]+=bh[x*64+y];}
  }
  double scst=0,sst=0;for(int x=0;x<64;x++)if(start(x)){scst+=c[x]+1;sst+=starts[x];}
  for(int x=0;x<64;x++)if(start(x)){double pr=x==14?.90:x==46?.055:x==62?.035:.0025;sw[x]=log((starts[x]+30*pr)/(sst+30)/((c[x]+1)/scst));}
  double norm=sw[14]-1;for(int x=0;x<64;x++)sw[x]-=norm;
  rweight=clamp(3*sqrt(max(0.,rpos/max(1.,rposn)-rneg/max(1.,rnegn))),.1,2.);
  double prior=param("CW_PRIOR",128);
  for(int x=0;x<64;x++)for(int y=0;y<64;y++){
   double p=(h[x*64+y]+prior*pc[y])/(hc[x]+prior);
   double q=(bh[x*64+y]+prior*pb[y])/(hb[x]+prior);
   lh[x*64+y]=.8*log(p/q)+.2*lc[y];
  }
 }
};
// All sequence-derived caches are rebuilt for every invocation.
static vector<Contig> readfa(const char*path){
 ifstream f(path);if(!f)throw runtime_error("cannot read FASTA");string l;vector<Contig>v;unordered_set<string> names;
 while(getline(f,l)){
  if(l.size()&&l[0]=='>'){istringstream ss(l.substr(1));string n;ss>>n;if(n.empty())throw runtime_error("empty FASTA identifier");if(!names.insert(n).second)throw runtime_error("duplicate FASTA identifier");v.push_back(Contig());v.back().name=n;}
  else if(v.size())for(char ch:l){int x=-1;switch(ch){case 'A':case 'a':x=0;break;case 'C':case 'c':x=1;break;case 'G':case 'g':x=2;break;case 'T':case 't':case 'U':case 'u':x=3;break;default:if(ch!=' '&&ch!='\t'&&ch!='\r')x=4;}if(x>=0)v.back().s[0].push_back(x);}
 }
 
 #pragma omp parallel for schedule(dynamic)
 for(int ci=0;ci<(int)v.size();ci++){auto&ct=v[ci];int n=ct.s[0].size();ct.s[1].resize(n);double ng=0,nb=0;for(int i=0;i<n;i++){int x=ct.s[0][i];ct.s[1][n-1-i]=x<4?3-x:4;if(x<4){nb++;ng+=(x==1||x==2);}}ct.gc=ng/max(1.,nb);for(int d=0;d<2;d++){ct.tri[d].assign(n,-1);for(int i=0;i+2<n;i++)ct.tri[d][i]=codon(ct.s[d],i);ct.rb[d]=rbs_profile(ct.s[d],ct.tri[d]);}}return v;
}
// Enumerate maximal stop-delimited ORFs in all six frames. Ambiguous triplets
// break an ORF. Edge fragments can start without an initiator codon.
static vector<Orf> orfs(const Contig&ct,int code){
 vector<Orf>ret;int n=ct.s[0].size();
 for(int d=0;d<2;d++)for(int f=0;f<3;f++){
  int a=f;bool p5=true;vector<int>starts;
  for(int i=f;i+2<n;i+=3){int x=ct.tri[d][i];if(start(x))starts.push_back(i);
   if(x<0||stop(x,code)){
    if(i+3-a>=90&&(starts.size()||p5)){Orf o{d,a,i+3,p5,x<0,starts};ret.push_back(move(o));}
    a=i+3;p5=x<0;starts.clear();
   }
  }
  int e=n-(n-f)%3;
  if(e-a>=90&&(starts.size()||p5))ret.push_back(Orf{d,a,e,p5,true,starts});
 }return ret;
}
static vector<float> rbs_profile(const vector<unsigned char>&s,const vector<signed char>&tri){
 static const array<float,4096> lookup=[](){
  array<float,4096>a{};vector<pair<string,float>> motifs={{"AGGAGG",6},{"GGAGG",5},{"AGGAG",5},{"GGAG",3.7},{"GAGG",3.7},{"AGGA",3.2},{"AGG",1.5},{"GGA",1.0}};
  for(auto&m:motifs){int k=0,mask=(1<<(2*m.first.size()))-1;for(char ch:m.first)k=k*4+(ch=='G'?2:0);for(int x=0;x<4096;x++)if((x&mask)==k)a[x]=max(a[x],m.second);}return a;
 }();
 int n=s.size(),k=0,valid=0;vector<float>motif(n+1),out(n);
 for(int i=0;i<n;i++){if(s[i]>3){valid=0;k=0;continue;}k=((k<<2)|s[i])&4095;valid++;if(valid>=6)motif[i+1]=lookup[k];else if(valid>=3){int padded=k|((1<<(12-2*valid))-1)<<(2*valid);motif[i+1]=lookup[padded];}}
 for(int u=0;u<n;u++)if(start(tri[u])){float best=0;for(int gap=3;gap<=14&&gap<=u;gap++)best=max(best,motif[u-gap]-(float)(.12*abs(gap-7)));out[u]=best;}
 return out;
}
// Prefix sums make every candidate start score constant-time after a linear
// scan. Only the highest-scoring alternatives per stop enter the main graph.
static vector<Gene> candidates(const Contig&ct,const vector<Orf>&os,const Model*model,int keepLimit=6){
 vector<Gene>v;int n=ct.s[0].size();array<vector<double>,2> pref,pg;
 double cost=param("CW_COST",10),rbswt=param("CW_RBS",1),seedwt=param("CW_SEEDPRIOR",.3),mix=param("CW_GMIX",1000000),p5bonus=param("CW_P5",5),p3bonus=param("CW_P3",3);
 bool adaptive=param("CW_ADAPT",1),adaptiveStart=param("CW_STARTADAPT",1),wantGeneric=!model||mix<1e5||getenv("CW_DUMP");
 double rw=model&&adaptive?model->rweight:1;int keep=model?(int)param("CW_KEEP",keepLimit):1;
 for(int d=0;d<2;d++){
  if(model)pref[d].assign(n+3,0);if(wantGeneric)pg[d].assign(n+3,0);
  for(int i=0;i+2<n;i++){int x=ct.tri[d][i],a=i>=3?ct.tri[d][i-3]:-1;double sc=0;if(model&&x>=0)sc=a<0?model->lc[x]:model->lh[a*64+x];if(model)pref[d][i+3]=pref[d][i]+sc;if(wantGeneric)pg[d][i+3]=pg[d][i]+(x>=0?(model?model->lg[x]:generic[x]):0);}
 }
 for(int oi=0;oi<(int)os.size();oi++){
  const auto&o=os[oi];vector<Gene>best;
  vector<int>starts=o.starts;if(o.p5&&(starts.empty()||starts[0]>o.u))starts.insert(starts.begin(),o.u);
  for(int u:starts){int len=o.v-u;if(len<90)continue;bool p5=o.p5&&u==o.u;if(!p5&&!canonical(ct.tri[o.dir][u])&&len<150)continue;if(!model&&!p5&&!canonical(ct.tri[o.dir][u]))continue;
   Gene g;g.u=u;g.v=o.v;g.dir=o.dir;g.l=o.dir?n-o.v:u;g.r=o.dir?n-u:o.v;g.oid=oi;g.p5=p5;g.p3=o.p3;
   if(!model){g.coding=len*(1+log(max(90,len)/90.)*.3)/60.;g.init=0;g.score=g.coding-7;double gs=pg[o.dir][o.v-3]-pg[o.dir][u];g.score+=seedwt*gs;}
   else{
    int z=o.v-(o.p3?0:3);g.coding=pref[o.dir][z]-pref[o.dir][u+3];g.generic=wantGeneric?pg[o.dir][z]-pg[o.dir][u+3]:0;g.coding=max(g.coding,g.generic-mix);
    int cod=ct.tri[o.dir][u];double bias=adaptiveStart?model->sw[cod]:(cod==14?1:cod==46?-.5:cod==62?-1.2:-5);g.init=p5?0:rbswt*rw*ct.rb[o.dir][u]+bias;
    g.score=g.coding+g.init-cost+(p5?p5bonus:0)+(o.p3?p3bonus:0);
   }
   best.push_back(g);
  }
  if(best.empty())continue;
  auto cmp=[](const Gene&a,const Gene&b){return a.score!=b.score?a.score>b.score:a.u<b.u;};
  if((int)best.size()>keep){nth_element(best.begin(),best.begin()+keep,best.end(),cmp);best.resize(keep);}sort(best.begin(),best.end(),cmp);
  for(int k=0;k<min(keep,(int)best.size());k++)v.push_back(best[k]);
 }
 return v;
}
// Maximum-score monotone path through intervals, with bounded penalized
// overlaps and a small reward for adjacent, co-directed termination/initiation.
static vector<Gene> select(vector<Gene>v,double*value=nullptr){
 sort(v.begin(),v.end(),[](const Gene&a,const Gene&b){return a.r!=b.r?a.r<b.r:a.l<b.l;});
 int n=v.size();vector<double>dp(n),prefix(n);vector<int>prev(n,-1),pindex(n,-1),ends(n);
 double ovwt=param("CW_OVERLAP",.15),couple=param("CW_COUPLE",2);int maxover=param("CW_MAXOVER",90);
 for(int i=0;i<n;i++){
  ends[i]=v[i].r;int j=upper_bound(ends.begin(),ends.begin()+i,v[i].l)-ends.begin()-1;
  double best=0;int bestid=-1;
  if(j>=0){best=prefix[j];bestid=pindex[j];}
  int jb=lower_bound(ends.begin(),ends.begin()+i,v[i].l-30)-ends.begin();
  for(int k=jb;k<i;k++){
   int ov=v[k].r-v[i].l;if(ov>maxover||v[k].r>=v[i].r||v[k].l>=v[i].l)continue;
   int maxo=maxover;if(ov>maxo)continue;
   double pen=ovwt*max(0,ov-4)+(v[k].dir!=v[i].dir?.6:0);
   if(v[k].dir==v[i].dir){if(ov==1||ov==4)pen-=couple;else if(ov<=0&&ov>=-12)pen-=couple*.25;}
   double s=dp[k]-pen;if(s>best){best=s;bestid=k;}
  }
  dp[i]=best+v[i].score;prev[i]=bestid;
  prefix[i]=i?prefix[i-1]:0;pindex[i]=i?pindex[i-1]:-1;
  if(dp[i]>prefix[i]){prefix[i]=dp[i];pindex[i]=i;}
 }
 vector<Gene>out;if(value)*value=n?prefix.back():0;
 if(n)for(int i=pindex.back();i>=0;i=prev[i])out.push_back(v[i]);reverse(out.begin(),out.end());return out;
}
struct Result{vector<vector<Gene>>genes;Model model;vector<Model> bins;bool stratified=false;double val=0,nt=0;int code=0,iterations=0;};
// Self-training starts with long, largely nonoverlapping ORFs. GC-stratified
// pools keep heterogeneous assemblies from forcing one coding model on all
// contigs. Stop identities, rather than chosen start variants, control convergence.
static Result predict(const vector<Contig>&ct,int code){
 Result res;res.code=code;res.genes.resize(ct.size());vector<vector<Orf>>os(ct.size());
 double minGC=1,maxGC=0;for(auto&c:ct)if(c.s[0].size()>3000){minGC=min(minGC,c.gc);maxGC=max(maxGC,c.gc);}
 if(ct.size()>100){minGC=1;maxGC=0;for(auto&c:ct){minGC=min(minGC,c.gc);maxGC=max(maxGC,c.gc);}}
 res.stratified=ct.size()>1&&maxGC-minGC>param("CW_GCRANGE",.09);
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<(int)ct.size();i++){os[i]=orfs(ct[i],code);res.genes[i]=select(candidates(ct[i],os[i],nullptr));}
 int iters=(int)param("CW_ITERS",4);double trainmin=param("CW_TRAINMIN",180);
 for(int iter=0;iter<iters;iter++){
  Model model;vector<Model>bins(res.stratified?21:0);
  int groups=res.stratified?21:1,workers=omp_in_parallel()?1:omp_get_max_threads();
  vector<Model> perthread(groups*workers);
  #pragma omp parallel for num_threads(workers) schedule(dynamic)
  for(int i=0;i<(int)ct.size();i++){
   int bin=res.stratified?clamp((int)round(ct[i].gc*20),0,20):0;Model&local=perthread[omp_get_thread_num()*groups+bin];
   for(const auto&g:res.genes[i])if(g.len()>=(iter==0?600:trainmin))local.add(ct[i],g);
  }
  vector<Model>raw(groups);for(int j=0;j<groups;j++){for(int t=0;t<workers;t++)raw[j].merge(perthread[t*groups+j],1);model.merge(raw[j],1);}
  if(res.stratified)for(int j=0;j<groups;j++)for(int k=max(0,j-1);k<=min(20,j+1);k++)bins[j].merge(raw[k],j==k?1:.35);
  if(model.nt<3000)for(int i=0;i<(int)ct.size();i++)for(const auto&g:res.genes[i])if(g.len()>=180&&g.len()<600)model.add(ct[i],g);
  if(res.stratified){for(auto&b:bins){double wt=max(0.,15000-b.nt)/max(1.,model.nt);b.merge(model,wt);b.finish(code);}res.bins=bins;}
  model.finish(code);res.model=model;
  vector<double>vals(ct.size());vector<int>changes(ct.size()),numbers(ct.size());
  #pragma omp parallel for schedule(dynamic)
  for(int i=0;i<(int)ct.size();i++){
   auto next=select(candidates(ct[i],os[i],res.stratified?&bins[clamp((int)round(ct[i].gc*20),0,20)]:&model),&vals[i]);
   vector<int>oldids,newids;for(auto&g:res.genes[i])oldids.push_back(g.oid);for(auto&g:next)newids.push_back(g.oid);sort(oldids.begin(),oldids.end());sort(newids.begin(),newids.end());
   int a=0,b=0,matches=0;while(a<(int)oldids.size()&&b<(int)newids.size()){if(oldids[a]==newids[b]){matches++;a++;b++;}else if(oldids[a]<newids[b])a++;else b++;}
   changes[i]=oldids.size()+newids.size()-2*matches;numbers[i]=next.size();res.genes[i]=move(next);
  }
  res.val=accumulate(vals.begin(),vals.end(),0.);res.iterations=iter+1;
  int changed=accumulate(changes.begin(),changes.end(),0),number=accumulate(numbers.begin(),numbers.end(),0);
  if(iter>=1&&param("CW_EARLY",1)&&changed<=max(2.,.01*number))break;

 }
 for(auto&vv:res.genes)for(auto&g:vv)res.nt+=g.len();return res;
}
// A separate, conservative initiation/ORF-survival model can recover overlapping
// genes in compact inputs. Poorly trained inputs require nearby stop boundaries.
static void recover_small(const vector<Contig>&ct,Result&res){
 double total=0;for(auto&c:ct)total+=c.s[0].size();if(total>250000||param("CW_RESCUE",1)==0)return;
 for(int ci=0;ci<(int)ct.size();ci++){
  if(ct[ci].s[0].size()<1000)continue;
  const Model&m=res.stratified?res.bins[clamp((int)round(ct[ci].gc*20),0,20)]:res.model;
  if(m.rweight<.8)continue;
  bool limited=m.rposn<15;
  auto os=orfs(ct[ci],res.code);auto cand=candidates(ct[ci],os,&m,1000000);auto&chosen=res.genes[ci];
  double bg=accumulate(m.b.begin(),m.b.end(),0.),ps=0;for(int x=0;x<64;x++)if(stop(x,res.code))ps+=m.b[x]/max(1.,bg);
  double survival=-log(max(.9,1-ps))/3;
  vector<Gene> extras;
  for(auto g:cand){
   if(g.p5||g.p3||!canonical(ct[ci].tri[g.dir][g.u]))continue;
   bool same=false,near=false,boundary=false;double ov=0,orient=0,nt=0;
   for(auto&h:chosen){if(h.dir==g.dir&&h.v==g.v){same=true;break;}
    if(h.dir==g.dir&&abs(h.u-g.u)<15)near=true;
    if(h.dir==g.dir&&!h.p3&&abs(h.v-g.v)<=15)boundary=true;
    ov=max(ov,(double)max(0,min(g.r,h.r)-max(g.l,h.l)));
    int amount=max(0,min(g.r+2500,h.r)-max(g.l-2500,h.l));nt+=amount;if(h.dir==g.dir)orient+=amount;
   }
   if(same||near||(limited&&!boundary))continue;
   double motif=ct[ci].rb[g.dir][g.u],agreement=nt?orient/nt:.5;
   double simple=2*motif+min(7.,survival*g.len())-param("CW_RECOST",11.25)+(ct[ci].tri[g.dir][g.u]==14?.5:0)-3*(1-agreement);
   double extended=g.score-.22*ov-5;
   if(extended<=0&&(agreement<.55||(ov>.8*g.len()&&g.len()<135&&motif<4.7)))continue;
   g.score=max(simple,extended);
   if(g.score>0)extras.push_back(g);
  }
  sort(extras.begin(),extras.end(),[](const Gene&a,const Gene&b){return a.score>b.score;});
  for(auto&g:extras){bool conflict=false;for(auto&h:chosen)if(h.dir==g.dir&&(h.v==g.v||abs(h.u-g.u)<15)){conflict=true;break;}if(!conflict)chosen.push_back(g);}
  sort(chosen.begin(),chosen.end(),[](const Gene&a,const Gene&b){return a.l<b.l;});
 }
}
int main(int argc,char**argv){
 try{
 if(argc!=4){cerr<<"usage: caller genome.fna out.gff3 threads\n";return 2;}
 omp_set_dynamic(0);
 omp_set_max_active_levels(1); // Prevent nested OpenMP teams exceeding <threads>.
 omp_set_num_threads(max(1,atoi(argv[3])));
 string ex=argv[0],folder=ex.substr(0,ex.find_last_of("/\\")+1);
 ifstream pri(getenv("CW_PRIORFILE")?getenv("CW_PRIORFILE"):(folder+"prior.txt"));
 string line;bool loaded=false;
 while(getline(pri,line)){
  if(line.empty()||line[0]=='#')continue;
  istringstream ss(line);loaded=true;
  for(double&x:generic)if(!(ss>>x)||!isfinite(x)){loaded=false;break;}
  break;
 }
 if(!loaded)throw runtime_error("missing or invalid prior.txt");
 auto ct=readfa(argv[1]);size_t total=0;for(auto&c:ct)total+=c.s[0].size();
 if(ct.empty()||total==0)throw runtime_error("empty FASTA");

 int force=(int)param("CW_CODE",-1);if(force>2)throw runtime_error("CW_CODE must be 0, 1 or 2");Result best;
 if(force>=0)best=predict(ct,force);
 else{
  array<Result,3> hypotheses;
  if(ct.size()<4){
   #pragma omp parallel for num_threads(min(3,max(1,atoi(argv[3])))) schedule(static)
   for(int code=0;code<3;code++)hypotheses[code]=predict(ct,code);
  }else for(int code=0;code<3;code++)hypotheses[code]=predict(ct,code);
  best=move(hypotheses[0]);double standard=best.val;
  cerr<<"code=0 objective="<<best.val<<" coding_nt="<<best.nt<<" rbs_weight="<<best.model.rweight<<" iterations="<<best.iterations<<"\n";
  for(int code=1;code<3;code++){auto&alt=hypotheses[code];cerr<<"code="<<code<<" objective="<<alt.val<<" coding_nt="<<alt.nt<<" rbs_weight="<<alt.model.rweight<<" iterations="<<alt.iterations<<"\n";if(alt.val>standard*1.02+30&&alt.val>best.val)best=move(alt);}
 }
 recover_small(ct,best);
 if(const char* dump=getenv("CW_DUMP")){ofstream ds(dump);ds<<"contig\tl\tr\tdir\tscore\tcoding\tinit\tgeneric\tp5\tp3\n";for(int i=0;i<(int)ct.size();i++){auto os=orfs(ct[i],best.code);for(const auto&g:candidates(ct[i],os,best.stratified?&best.bins[clamp((int)round(ct[i].gc*20),0,20)]:&best.model))ds<<ct[i].name<<"\t"<<g.l+1<<"\t"<<g.r<<"\t"<<g.dir<<"\t"<<g.score<<"\t"<<g.coding<<"\t"<<g.init<<"\t"<<g.generic<<"\t"<<g.p5<<"\t"<<g.p3<<"\n";}}
 ofstream out(argv[2]);if(!out)throw runtime_error("cannot write output");out<<"##gff-version 3\n";int id=0;
 for(int i=0;i<(int)ct.size();i++)for(const auto&g:best.genes[i])if(!g.p3||g.v>=(int)ct[i].s[0].size()-2)out<<ct[i].name<<"\tCodonWeave\tCDS\t"<<g.l+1<<"\t"<<g.r<<"\t"<<g.score<<"\t"<<(g.dir?'-':'+')<<"\t0\tID=cw"<<++id<<";partial="<<g.p5<<g.p3<<";stop_set="<<best.code<<"\n";
 out.flush();if(!out)throw runtime_error("failed to write GFF3");
 cerr<<"selected_code="<<best.code<<" genes="<<id<<"\n";
 }catch(exception&e){cerr<<"CodonWeave: "<<e.what()<<"\n";return 1;}return 0;
}
