// Boltzmann alignment partition function. Five states represent matches and
// short/long affine insertions on either sequence; no opposing gap transition.
float long_open=22.f,long_extend=.05f;
int double_gap=0;
size_t hmm_cell_budget=24000000;
int ensemble=0;float mix_power=1;
float context_strength=0;int context_log=0,context_neighbors=4;
bool context_active=false;
vector<vector<array<float,21>>> context_rows;
struct PosteriorModel {int mat;float opening,extension,temperature,longopening,longextension;int dual;};
Sparse posterior_long(int ai,int bi);
Sparse posterior_model(int ai,int bi,PosteriorModel model) {
    const auto &a=seqs[ai].a,&b=seqs[bi].a;
    int n=a.size(),m=b.size(),w=m+1;
    if((size_t)n*m>hmm_cell_budget)return posterior_long(ai,bi);
    float go=model.opening,ge=model.extension,temp=model.temperature;
    float long_open=model.longopening,long_extend=model.longextension;int double_gap=model.dual;
    vector<float> fm((size_t)(n+1)*w,NEG);
    array<vector<float>,4> prev,cur;
    for(auto&v:prev)v.assign(w,NEG);
    for(auto&v:cur)v.assign(w,NEG);
    float sm[21][21];for(int x=0;x<21;x++)for(int y=0;y<21;y++)sm[x][y]=(sub_mat(x,y,model.mat)+offset)/temp;
    bool ctx=context_active;
    vector<array<float,21>> aps,bps;
    if(ctx) {
        aps.resize(n);bps.resize(m);
        for(int side=0;side<2;side++) {
            const auto &counts=context_rows[side?bi:ai];auto &ps=side?bps:aps;
            for(int i=0;i<(int)ps.size();i++)for(int x=0;x<21;x++) {
                float v=0;for(int y=0;y<21;y++)v+=counts[i][y]*(context_log?expf(sub_mat(x,y,model.mat)*.3f):sub_mat(x,y,model.mat));
                if(context_log)v=logf(max(v,1e-20f))/.3f;
                ps[i][x]=(v+offset)/temp;
            }
        }
    }
    const float logcut=logf(cutoff);
    const float op=go/temp,ex=ge/temp,op2=long_open/temp,ex2=long_extend/temp;
    const float te=terminal/temp,to=terminal_open/temp;
    fm[0]=0;
    for(int j=1;j<=m;j++)prev[1][j]=-to-(j-1)*te;
    for(int i=1;i<=n;i++) {
        for(auto&v:cur)v[0]=NEG;
        cur[0][0]=-to-(i-1)*te;
        size_t row=(size_t)i*w,old=row-w;
        for(int j=1;j<=m;j++) {
            float t=ladd3(fm[old+j-1],prev[0][j-1],prev[1][j-1]);
            if(double_gap)t=ladd3(t,prev[2][j-1],prev[3][j-1]);
            float score=sm[a[i-1]][b[j-1]];
            if(ctx)score=score*(1-context_strength)+.5f*context_strength*(aps[i-1][b[j-1]]+bps[j-1][a[i-1]]);
            fm[row+j]=score+t;
            cur[0][j]=ladd(fm[old+j]-(j==m?to:op),prev[0][j]-(j==m?te:ex));
            cur[1][j]=ladd(fm[row+j-1]-(i==n?to:op),cur[1][j-1]-(i==n?te:ex));
            if(double_gap) {
                cur[2][j]=j==m?NEG:ladd(fm[old+j]-op2,prev[2][j]-ex2);
                cur[3][j]=i==n?NEG:ladd(fm[row+j-1]-op2,cur[3][j-1]-ex2);
            }
        }
        prev.swap(cur);
    }
    float z=ladd3(fm.back(),prev[0][m],prev[1][m]);
    if(double_gap)z=ladd3(z,prev[2][m],prev[3][m]);
    array<vector<float>,5> back,next;
    for(auto&v:back)v.assign(w,NEG);
    for(auto&v:next)v.assign(w,NEG);
    vector<vector<Entry>> rows(n);
    for(int i=n;i>=0;i--) {
        for(int j=m;j>=0;j--) {
            if(i==n&&j==m)for(auto&v:back)v[j]=0;
            else {
                float d=NEG;
                if(i<n&&j<m){float score=sm[a[i]][b[j]];if(ctx)score=score*(1-context_strength)+.5f*context_strength*(aps[i][b[j]]+bps[j][a[i]]);d=score+next[0][j+1];}
                float xx=i<n?next[1][j]:NEG,yy=j<m?back[2][j+1]:NEG;
                bool edgeX=j==0||j==m,edgeY=i==0||i==n;
                back[0][j]=ladd3(d,xx-(edgeX?to:op),yy-(edgeY?to:op));
                back[1][j]=ladd(d,xx-(edgeX?te:ex));
                back[2][j]=ladd(d,yy-(edgeY?te:ex));
                if(double_gap) {
                    float xx2=i<n&&!edgeX?next[3][j]:NEG,yy2=j<m&&!edgeY?back[4][j+1]:NEG;
                    back[0][j]=ladd3(back[0][j],xx2-op2,yy2-op2);
                    back[3][j]=ladd(d,xx2-ex2);
                    back[4][j]=ladd(d,yy2-ex2);
                }
            }
            if(i>0&&j>0) {
                float logp=min(0.f,fm[(size_t)i*w+j]+back[0][j]-z);
                if(logp>=logcut)rows[i-1].push_back({j-1,expf(logp)});
            }
        }
        back.swap(next);
    }
    Sparse p(n,m);
    for(int i=0;i<n;i++){
        p.ptr[i]=p.e.size();reverse(rows[i].begin(),rows[i].end());
        p.e.insert(p.e.end(),rows[i].begin(),rows[i].end());
    }
    p.ptr[n]=p.e.size();return p;
}

Sparse combine_posteriors(const Sparse&a,const Sparse&b) {
    Sparse c(a.n,a.m);
    for(int i=0;i<a.n;i++) {
        c.ptr[i]=c.e.size();int u=a.ptr[i],v=b.ptr[i];
        while(u<a.ptr[i+1]||v<b.ptr[i+1]) {
            int j=min(u<a.ptr[i+1]?a.e[u].j:a.m,v<b.ptr[i+1]?b.e[v].j:b.m);
            float x=0,y=0;if(u<a.ptr[i+1]&&a.e[u].j==j)x=a.e[u++].p;if(v<b.ptr[i+1]&&b.e[v].j==j)y=b.e[v++].p;
            float p=mix_power==1?.5f*(x+y):sqrtf(.5f*(x*x+y*y));
            if(p>=cutoff)c.e.push_back({j,p});
        }
    }c.ptr[a.n]=c.e.size();return c;
}
Sparse posterior(int ai,int bi) {
    PosteriorModel p{matrix_type,go,ge,temp,long_open,long_extend,double_gap};
    Sparse a=posterior_model(ai,bi,p);
    if(ensemble) {
        PosteriorModel q=p;
        if(ensemble==1){q.mat=0;q.opening=13;q.extension=.6f;q.temperature=2.5f;q.dual=0;}
        if(ensemble==2){q.opening=10;q.extension=.8f;q.temperature=1.8f;q.dual=0;}
        if(ensemble==3){q.dual=!q.dual;}
        if(ensemble==4){q.mat=3;q.opening=14;q.extension=.6f;q.temperature=2.5f;q.dual=0;}
        if(ensemble==6){q.mat=5;q.opening=16;q.extension=1.2f;q.temperature=3.5f;q.dual=0;}
        if(ensemble==7){q.mat=4;q.opening=22;q.extension=1;q.temperature=5;q.dual=0;}
        if(ensemble==5){q.mat=2;q.opening=17;q.extension=1.5f;q.temperature=3.f;q.dual=1;q.longopening=25;}
        a=combine_posteriors(a,posterior_model(ai,bi,q));
    }
    return a;
}
