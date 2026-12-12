#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>
#include <unordered_map>
#include <omp.h>
using namespace std;
static const float NEG=-1e30f;
static const string AA="ARNDCQEGHILKMFPSTWYV";
static const int B62[20][20]={
{4,-1,-2,-2,0,-1,-1,0,-2,-1,-1,-1,-1,-2,-1,1,0,-3,-2,0},
{-1,5,0,-2,-3,1,0,-2,0,-3,-2,2,-1,-3,-2,-1,-1,-3,-2,-3},
{-2,0,6,1,-3,0,0,0,1,-3,-3,0,-2,-3,-2,1,0,-4,-2,-3},
{-2,-2,1,6,-3,0,2,-1,-1,-3,-4,-1,-3,-3,-1,0,-1,-4,-3,-3},
{0,-3,-3,-3,9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1},
{-1,1,0,0,-3,5,2,-2,0,-3,-2,1,0,-3,-1,0,-1,-2,-1,-2},
{-1,0,0,2,-4,2,5,-2,0,-3,-3,1,-2,-3,-1,0,-1,-3,-2,-2},
{0,-2,0,-1,-3,-2,-2,6,-2,-4,-4,-2,-3,-3,-2,0,-2,-2,-3,-3},
{-2,0,1,-1,-3,0,0,-2,8,-3,-3,-1,-2,-1,-2,-1,-2,-2,2,-3},
{-1,-3,-3,-3,-1,-3,-3,-4,-3,4,2,-3,1,0,-3,-2,-1,-3,-1,3},
{-1,-2,-3,-4,-1,-2,-3,-4,-3,2,4,-2,2,0,-3,-2,-1,-2,-1,1},
{-1,2,0,-1,-3,1,1,-2,-1,-3,-2,5,-1,-3,-1,0,-1,-3,-2,-2},
{-1,-1,-2,-3,-1,0,-2,-3,-2,1,2,-1,5,0,-2,-1,-1,-1,-1,1},
{-2,-3,-3,-3,-2,-3,-3,-3,-1,0,0,-3,0,6,-4,-2,-2,1,3,-1},
{-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4,7,-1,-1,-4,-3,-2},
{1,-1,1,0,-1,0,0,0,-1,-2,-2,0,-1,-2,-1,4,1,-3,-2,-2},
{0,-1,0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1,1,5,-2,-2,0},
{-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1,1,-4,-3,-2,11,2,-3},
{-2,-2,-2,-3,-2,-1,-2,-3,2,-1,-1,-2,-1,3,-3,-2,-2,2,7,-1},
{0,-3,-3,-3,-1,-2,-2,-3,-3,3,1,-2,1,-1,-2,-2,0,-3,-1,4}};

#include "matrices.h"
#include "evolution.h"
int matrix_type=5;
float go=16,ge=1.2,temp=3.5,terminal=0,terminal_open=4,cutoff=.01,offset=0;
int consistency=2,refines=40;
float logaddtab[16002];
inline float ladd(float a,float b){if(a<b)swap(a,b);float d=a-b;if(d>=16)return a;float x=d*1000;int k=(int)x;return a+logaddtab[k]+(x-k)*(logaddtab[k+1]-logaddtab[k]);}
inline float ladd3(float a,float b,float c){return ladd(ladd(a,b),c);}
struct Seq{string name,s;vector<int> a;};
vector<Seq> seqs;
int code(char c){auto p=AA.find(c);if(p!=string::npos)return p;if(c=='U')return 4;if(c=='O')return 11;return 20;}
float sub_mat(int a,int b,int mat){if(a>=20||b>=20)return -1; if(mat==1)return GONNET[a][b]; if(mat==2)return VTML160[a][b];if(mat==3)return VTML250[a][b];if(mat==4)return GONNET160[a][b];if(mat==5)return GONNET200[a][b];if(mat==6)return GONNET120[a][b];return B62[a][b];}
float sub(int a,int b){return sub_mat(a,b,matrix_type);}
struct Entry{int j;float p;};
struct Sparse{
 int n=0,m=0;vector<int> ptr;vector<Entry> e;
 Sparse(){} Sparse(int a,int b):n(a),m(b),ptr(a+1,0){}
 Sparse transpose()const{Sparse t(m,n);for(auto x:e)++t.ptr[x.j+1];for(int i=1;i<=m;i++)t.ptr[i]+=t.ptr[i-1];t.e.resize(e.size());auto p=t.ptr;for(int i=0;i<n;i++)for(int k=ptr[i];k<ptr[i+1];k++)t.e[p[e[k].j]++]={i,e[k].p};return t;}
};
using Library=vector<vector<Sparse>>;
vector<float> consweights;float weight_strength=0,mea_shift=0,mea_open=.075;int refine_style=0,small_enumeration=1;
vector<vector<vector<int>>> bridges;int bridge_limit=32;float bridge_power=0;vector<vector<float>> bridge_dist;
#include "posterior.h"
float mea(const Sparse&p){vector<float>prev(p.m+1),cur(p.m+1);for(int i=0;i<p.n;i++){int k=p.ptr[i];cur[0]=0;for(int j=0;j<p.m;j++){float s=0;if(k<p.ptr[i+1]&&p.e[k].j==j)s=p.e[k++].p;cur[j+1]=max({prev[j]+s,prev[j+1],cur[j]});}cur.swap(prev);}return prev.back()/max(1,min(p.n,p.m));}
void make_context(const Library&lib,const vector<vector<float>>&dist) {
 int n=lib.size();context_rows.resize(n);
 for(int x=0;x<n;x++) {
  int len=seqs[x].s.size();context_rows[x].assign(len,{});auto&c=context_rows[x];
  for(int i=0;i<len;i++)c[i][seqs[x].a[i]]=2;
  vector<int>near;for(int z=0;z<n;z++)if(z!=x)near.push_back(z);
  sort(near.begin(),near.end(),[&](int a,int b){return dist[x][a]<dist[x][b];});
  for(int k=0;k<min(context_neighbors,(int)near.size());k++) {
   int z=near[k];const Sparse&p=lib[x][z];
   for(int i=0;i<len;i++)for(int u=p.ptr[i];u<p.ptr[i+1];u++)c[i][seqs[z].a[p.e[u].j]]+=p.e[u].p;
  }
  for(auto&row:c){float sum=accumulate(row.begin(),row.end(),0.f);for(float&v:row)v/=sum;}
 }
}
void relax(Library &lib){int n=lib.size();vector<pair<int,int>>jobs;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)jobs.emplace_back(i,j);Library out(n,vector<Sparse>(n));
 #pragma omp parallel for schedule(dynamic)
 for(int task=0;task<(int)jobs.size();task++){auto [x,y]=jobs[task];const Sparse&p=lib[x][y];Sparse r(p.n,p.m);vector<float>row(p.m);
  vector<float>zw(n);float totalweight=consweights[x]+consweights[y];
  for(int z:bridges[x][y]){float quality=min(1.f,2*sqrtf(max(0.f,(1-bridge_dist[x][z])*(1-bridge_dist[y][z]))));zw[z]=consweights[z]*powf(max(quality,.001f),bridge_power);totalweight+=zw[z];}
  for(int i=0;i<p.n;i++){fill(row.begin(),row.end(),0);for(int k=p.ptr[i];k<p.ptr[i+1];k++)row[p.e[k].j]=(consweights[x]+consweights[y])*p.e[k].p;
   for(int z:bridges[x][y]){const Sparse&a=lib[x][z],&b=lib[z][y];for(int u=a.ptr[i];u<a.ptr[i+1];u++){int kk=a.e[u].j;float v=a.e[u].p*zw[z];for(int t=b.ptr[kk];t<b.ptr[kk+1];t++)row[b.e[t].j]+=v*b.e[t].p;}}
   r.ptr[i]=r.e.size();for(int j=0;j<p.m;j++)if(row[j]/totalweight>=cutoff)r.e.push_back({j,row[j]/totalweight});
  }r.ptr[p.n]=r.e.size();out[x][y]=move(r);out[y][x]=out[x][y].transpose();
 }lib.swap(out);
}
struct Aln{vector<int>ids;vector<vector<int>>r;int len()const{return r.empty()?0:r[0].size();}};
Aln merge_profile(const Aln&,const Aln&);
Aln merge_path(const Aln&,const Aln&,const vector<uint8_t>&);
vector<uint8_t> decode_affine(int,int,const vector<float>&,float);
Aln singleton(int id){Aln a;a.ids={id};a.r.resize(1);a.r[0].resize(seqs[id].s.size());iota(a.r[0].begin(),a.r[0].end(),0);return a;}
vector<int> positions(const vector<int>&r,int n){vector<int>p(n);for(int i=0;i<(int)r.size();i++)if(r[i]>=0)p[r[i]]=i;return p;}
Aln merge_cons(const Aln&a,const Aln&b,const Library&lib){int n=a.len(),m=b.len(),w=m+1;if((size_t)n*m>16000000)return merge_profile(a,b);vector<float>s((size_t)n*m,0);
 for(int i=0;i<(int)a.ids.size();i++){auto p=positions(a.r[i],seqs[a.ids[i]].s.size());for(int j=0;j<(int)b.ids.size();j++){auto q=positions(b.r[j],seqs[b.ids[j]].s.size());const Sparse&z=lib[a.ids[i]][b.ids[j]];for(int r=0;r<z.n;r++)for(int k=z.ptr[r];k<z.ptr[r+1];k++)s[(size_t)p[r]*m+q[z.e[k].j]]+=z.e[k].p*consweights[a.ids[i]]*consweights[b.ids[j]];}}
 if(mea_open>0){float wa=0,wb=0;for(int id:a.ids)wa+=consweights[id];for(int id:b.ids)wb+=consweights[id];return merge_path(a,b,decode_affine(n,m,s,mea_open*wa*wb));}
 if(mea_shift>0){vector<float>ac(n),bc(m);for(int i=0;i<(int)a.ids.size();i++)for(int c=0;c<n;c++)if(a.r[i][c]>=0)ac[c]+=consweights[a.ids[i]];for(int j=0;j<(int)b.ids.size();j++)for(int c=0;c<m;c++)if(b.r[j][c]>=0)bc[c]+=consweights[b.ids[j]];for(int i=0;i<n;i++)for(int j=0;j<m;j++)s[(size_t)i*m+j]-=mea_shift*ac[i]*bc[j];}
 vector<float>prev(w),cur(w);vector<uint8_t>trace((size_t)(n+1)*w);for(int j=1;j<=m;j++)trace[j]=2;
 for(int i=1;i<=n;i++){trace[(size_t)i*w]=1;cur[0]=0;for(int j=1;j<=m;j++){float d=prev[j-1]+s[(size_t)(i-1)*m+j-1],u=prev[j],l=cur[j-1];uint8_t t=0;if(u>d){d=u;t=1;}if(l>d){d=l;t=2;}cur[j]=d;trace[(size_t)i*w+j]=t;}cur.swap(prev);}
 vector<uint8_t>ops;int i=n,j=m;while(i||j){int t=trace[(size_t)i*w+j];ops.push_back(t);if(t!=2)--i;if(t!=1)--j;}reverse(ops.begin(),ops.end());
 Aln c;c.ids=a.ids;c.ids.insert(c.ids.end(),b.ids.begin(),b.ids.end());c.r.resize(c.ids.size());for(auto&row:c.r)row.reserve(ops.size());i=j=0;for(auto t:ops){for(int k=0;k<(int)a.ids.size();k++)c.r[k].push_back(t==2?-1:a.r[k][i]);for(int k=0;k<(int)b.ids.size();k++)c.r[a.ids.size()+k].push_back(t==1?-1:b.r[k][j]);if(t!=2)++i;if(t!=1)++j;}return c;
}
Aln extract(const Aln&a,const vector<int>&indices){Aln r;for(int i:indices){r.ids.push_back(a.ids[i]);r.r.emplace_back();}for(int c=0;c<a.len();c++){bool any=false;for(int i:indices)if(a.r[i][c]>=0){any=true;break;}if(any)for(int k=0;k<(int)indices.size();k++)r.r[k].push_back(a.r[indices[k]][c]);}return r;}
Aln align_cons(int n){Library lib(n,vector<Sparse>(n));vector<pair<int,int>>jobs;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)jobs.emplace_back(i,j);vector<vector<float>>dist(2*n,vector<float>(2*n));
 #pragma omp parallel for schedule(dynamic)
 for(int t=0;t<(int)jobs.size();t++){auto[i,j]=jobs[t];lib[i][j]=posterior(i,j);lib[j][i]=lib[i][j].transpose();dist[i][j]=dist[j][i]=1-mea(lib[i][j]);}
 if(context_strength>0) {
  make_context(lib,dist);context_active=true;Library more(n,vector<Sparse>(n));
  #pragma omp parallel for schedule(dynamic)
  for(int t=0;t<(int)jobs.size();t++){auto[i,j]=jobs[t];more[i][j]=posterior(i,j);more[j][i]=more[i][j].transpose();dist[i][j]=dist[j][i]=1-mea(more[i][j]);}
  lib.swap(more);context_active=false;context_rows.clear();
 }
 consweights.assign(n,1);
 for(int i=0;i<n;i++){float den=1;for(int j=0;j<n;j++)if(i!=j)den+=powf(1-dist[i][j],2);consweights[i]=powf(den,-weight_strength);}
 bridge_dist=dist;bridges.assign(n,vector<vector<int>>(n));
 for(int x=0;x<n;x++)for(int y=x+1;y<n;y++) {
  auto&v=bridges[x][y];for(int z=0;z<n;z++)if(z!=x&&z!=y)v.push_back(z);
  if((int)v.size()>bridge_limit) {
   sort(v.begin(),v.end(),[&](int a,int b){float da=max(dist[x][a],dist[y][a])+.25f*min(dist[x][a],dist[y][a]);float db=max(dist[x][b],dist[y][b])+.25f*min(dist[x][b],dist[y][b]);return da<db;});v.resize(bridge_limit);
  }
 }
 for(int it=0;it<consistency;it++)relax(lib);
 vector<Aln>alns(2*n);vector<int>active,sizes(2*n);vector<vector<int>>clades;for(int i=0;i<n;i++){alns[i]=singleton(i);active.push_back(i);sizes[i]=1;}
 int next=n;while(active.size()>1){float best=1e30;int ai=0,bi=1;for(int a=0;a<(int)active.size();a++)for(int b=a+1;b<(int)active.size();b++)if(dist[active[a]][active[b]]<best){best=dist[active[a]][active[b]];ai=a;bi=b;}int x=active[ai],y=active[bi],z=next++;sizes[z]=sizes[x]+sizes[y];alns[z]=merge_cons(alns[x],alns[y],lib);if(sizes[z]<n)clades.push_back(alns[z].ids);alns[x]=Aln();alns[y]=Aln();for(int v:active)dist[z][v]=dist[v][z]=(dist[x][v]*sizes[x]+dist[y][v]*sizes[y])/sizes[z];active.erase(active.begin()+bi);active.erase(active.begin()+ai);active.push_back(z);}
 Aln out=move(alns[active[0]]);mt19937 rng(42);
 int rounds=refines;if(small_enumeration&&n<=5)rounds=min(rounds,3*((1<<(n-1))-1));
 for(int it=0;it<rounds;it++){
  vector<int>a,b;vector<bool>group(n);
  if(small_enumeration&&n<=5){int mask=1+it%((1<<(n-1))-1);for(int id=0;id<n;id++)group[id]=(mask>>id)&1;}
  else if(refine_style && it%(n+(int)clades.size()+1)<n)group[it%(n+(int)clades.size()+1)]=true;
  else if(refine_style && it%(n+(int)clades.size()+1)<n+(int)clades.size())for(int id:clades[it%(n+(int)clades.size()+1)-n])group[id]=true;
  else for(int id=0;id<n;id++)group[id]=rng()&1;
  for(int r=0;r<n;r++)(group[out.ids[r]]?a:b).push_back(r);
  if(a.empty()||b.empty())continue;
  out=merge_cons(extract(out,a),extract(out,b),lib);
 }return out;
}

#include "profiles.h"
vector<Seq> read_fasta(const string&path) {
    ifstream f(path);if(!f)throw runtime_error("Cannot open input");
    vector<Seq> v;string line;
    while(getline(f,line)) {
        size_t first=line.find_first_not_of(" \t\r\n");if(first==string::npos)continue;
        size_t last=line.find_last_not_of(" \t\r\n");line=line.substr(first,last-first+1);
        if(line[0]=='>') {
            if(line.size()==1)throw runtime_error("Empty FASTA header");
            v.push_back({line.substr(1),"",{}});
        } else {
            if(v.empty())throw runtime_error("Sequence before header");
            for(unsigned char c:line)if(!isspace(c)&&string("-~.+#").find(c)==string::npos)v.back().s+=toupper(c);
        }
    }
    if(!f.eof())throw runtime_error("Input read failure");
    for(auto&x:v)for(char c:x.s)x.a.push_back(code(c));
    if(v.empty())throw runtime_error("Empty FASTA");
    return v;
}
float envf(const char*k,float v){const char*s=getenv(k);return s?atof(s):v;}
void configure() {
    context_strength=envf("SW_CONTEXT",context_strength);
    context_log=envf("SW_CONTEXTLOG",context_log);
    context_neighbors=envf("SW_CONTEXTNEIGHBORS",context_neighbors);
    weight_strength=envf("SW_WEIGHT",weight_strength);
    mea_open=envf("SW_MEAOPEN",mea_open);mea_shift=envf("SW_MEASHIFT",mea_shift);
    small_enumeration=envf("SW_SMALLENUM",small_enumeration);refine_style=envf("SW_REFSTYLE",refine_style);
    ensemble=envf("SW_ENSEMBLE",ensemble);
    mix_power=envf("SW_MIXPOWER",mix_power);
    double_gap=envf("SW_DOUBLE",double_gap);
    long_open=envf("SW_LONGOPEN",long_open);
    long_extend=envf("SW_LONGEXT",long_extend);
    matrix_type=envf("SW_MATRIX",matrix_type);
    go=envf("SW_GO",go);ge=envf("SW_GE",ge);temp=envf("SW_TEMP",temp);
    terminal=envf("SW_TERMINAL",terminal);terminal_open=envf("SW_TOPEN",terminal_open);
    bridge_power=envf("SW_BRIDGEPOWER",bridge_power);offset=envf("SW_OFFSET",offset);bridge_limit=envf("SW_BRIDGES",bridge_limit);
    consistency=envf("SW_CONS",consistency);refines=envf("SW_REFINE",refines);
    profile_open=envf("SW_PGO",profile_open);profile_extend=envf("SW_PGE",profile_extend);
    profile_shift=envf("SW_PSHIFT",profile_shift);profile_log=envf("SW_PLOG",profile_log);
    link_weight_power=envf("SW_LINKWEIGHT",link_weight_power);query_open=envf("SW_QUERYOPEN",query_open);
    profile_cell_budget=envf("SW_PROFILE_CELLS",profile_cell_budget);hmm_cell_budget=envf("SW_HMM_CELLS",hmm_cell_budget);
    if(temp<=0||bridge_limit<0)throw runtime_error("Invalid model parameters");
}
void write_alignment(const string&path,const Aln&aln,const vector<Seq>&original) {
    if(aln.ids.size()!=seqs.size()||aln.r.size()!=seqs.size())throw runtime_error("Internal row count mismatch");
    vector<int>seen(seqs.size());unordered_map<string,int>lookup;
    for(int r=0;r<(int)aln.r.size();r++) {
        int id=aln.ids[r];if(id<0||id>=(int)seqs.size()||seen[id]++)throw runtime_error("Internal sequence ID mismatch");
        if((int)aln.r[r].size()!=aln.len())throw runtime_error("Internal ragged alignment");
        int pos=0;for(int x:aln.r[r])if(x>=0&&x!=pos++)throw runtime_error("Internal residue order mismatch");
        if(pos!=(int)seqs[id].s.size())throw runtime_error("Internal missing residue");
        lookup.emplace(seqs[id].s,r);
    }
    ofstream f(path);if(!f)throw runtime_error("Cannot open output");
    for(const auto&input:original) {
        int r=lookup.at(input.s);f<<'>'<<input.name<<'\n';
        for(int c=0;c<aln.len();c++) {
            f<<(aln.r[r][c]<0?'-':input.s[aln.r[r][c]]);
            if(c%80==79)f<<'\n';
        }
        if(aln.len()%80)f<<'\n';
    }
    f.close();if(!f)throw runtime_error("Output write failure");
}
int main(int argc,char**argv) {
    try {
        if(argc<3){cerr<<"Usage: run.sh input.fasta output.afa threads\n";return 2;}
        int threads=argc>3?max(1,atoi(argv[3])):1;
        omp_set_num_threads(threads);omp_set_dynamic(0);
        for(int i=0;i<=16001;i++)logaddtab[i]=log1pf(expf(-i*.001f));
        configure();vector<Seq> original=read_fasta(argv[1]);
        unordered_map<string,int>unique;
        for(const auto&s:original)if(unique.emplace(s.s,seqs.size()).second)seqs.push_back(s);
        if(envf("SW_CANONICAL",1))sort(seqs.begin(),seqs.end(),[](const Seq&a,const Seq&b){return a.s<b.s;});
        int n=seqs.size();double sum=0,squares=0;
        for(const auto&s:seqs){double l=s.s.size();sum+=l;squares+=l*l;}
        double pair_cells=(sum*sum-squares)*.5;
        Aln out;
        if(n==1)out=singleton(0);
        else if(envf("SW_MODE",0)==1)out=progressive_profile(kmer_distances());
        else if(n<=envf("SW_MAXCONS",160)&&pair_cells<=1e9)out=align_cons(n);
        else out=align_large(envf("SW_REPS",64),envf("SW_LINKS",4),envf("SW_PREFINE",0));
        write_alignment(argv[2],out,original);return 0;
    }catch(const exception&e){cerr<<"StrandWeave: "<<e.what()<<'\n';return 1;}
}
