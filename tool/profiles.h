// Profile operations and bounded representative expansion, original implementation.
struct ProfileColumn {
    array<float,21> f{}, score{};
    float occ=0, opening=0;
};
float profile_open=14.f,profile_extend=1.2f,profile_shift=0.f,profile_log=.2f;
vector<float> seqweight;
float link_weight_power=2,query_open=0;
size_t profile_cell_budget=16000000;
vector<ProfileColumn> make_profile(const Aln &a) {
    vector<ProfileColumn> p(a.len());
    float total=0;
    for(int id:a.ids)total+=seqweight.empty()?1:seqweight[id];
    for(int k=0;k<(int)a.ids.size();k++) {
        float w=(seqweight.empty()?1:seqweight[a.ids[k]])/max(total,1e-10f);
        for(int c=0;c<a.len();c++)if(a.r[k][c]>=0) {
            p[c].f[seqs[a.ids[k]].a[a.r[k][c]]]+=w;
            p[c].occ+=w;
            if(c==0||a.r[k][c-1]>=0)p[c].opening+=w;
        }
    }
    for(auto&c:p) {
        if(c.occ>0)for(float&v:c.f)v/=c.occ;
        for(int x=0;x<21;x++)for(int y=0;y<21;y++)
            c.score[x]+=c.f[y]*(profile_log>0?expf(sub(x,y)*profile_log):sub(x,y));
    }
    return p;
}
Aln merge_path(const Aln&a,const Aln&b,const vector<uint8_t>&ops) {
    Aln out;out.ids=a.ids;out.ids.insert(out.ids.end(),b.ids.begin(),b.ids.end());
    out.r.resize(out.ids.size());
    for(int k=0;k<(int)out.r.size();k++) {
        auto&row=out.r[k];row.reserve(ops.size());int pos=0;
        bool left=k<(int)a.r.size();const auto&old=left?a.r[k]:b.r[k-a.r.size()];
        for(int op:ops)row.push_back(op==(left?2:1)?-1:old[pos++]);
    }
    return out;
}
vector<uint8_t> decode_mea(int n,int m,const vector<float>&scores) {
    int w=m+1;vector<float>prev(w),cur(w);vector<uint8_t>trace((size_t)(n+1)*w);
    for(int j=1;j<=m;j++)trace[j]=2;
    for(int i=1;i<=n;i++) {
        trace[(size_t)i*w]=1;cur[0]=0;
        for(int j=1;j<=m;j++) {
            float s=prev[j-1]+scores[(size_t)(i-1)*m+j-1];int t=0;
            if(prev[j]>s){s=prev[j];t=1;}
            if(cur[j-1]>s){s=cur[j-1];t=2;}
            cur[j]=s;trace[(size_t)i*w+j]=t;
        }
        cur.swap(prev);
    }
    vector<uint8_t>ops;int i=n,j=m;
    while(i||j){int t=trace[(size_t)i*w+j];ops.push_back(t);if(t!=2)--i;if(t!=1)--j;}
    reverse(ops.begin(),ops.end());return ops;
}
vector<int> corridor_centers(const vector<ProfileColumn>&a,const vector<ProfileColumn>&b) {
    int n=a.size(),m=b.size();vector<int>center(n+1);
    for(int i=0;i<=n;i++)center[i]=n?(long long)i*m/n:0;
    auto words=[](const vector<ProfileColumn>&p){
        vector<int>letters;for(const auto&c:p)letters.push_back(max_element(c.f.begin(),c.f.end())-c.f.begin());
        unordered_map<int,int>map;
        for(int i=4;i<(int)letters.size();i++) {
            int word=0,mask=0;for(int k=i-4;k<=i;k++){word=word*21+letters[k];mask|=1<<letters[k];}
            if(__builtin_popcount((unsigned)mask)<3)continue;
            auto it=map.find(word);if(it==map.end())map[word]=i+1;else it->second=-1;
        }return map;
    };
    auto wa=words(a),wb=words(b);vector<pair<int,int>>hits;
    for(auto[k,i]:wa)if(i>0){auto it=wb.find(k);if(it!=wb.end()&&it->second>0)hits.push_back({i,it->second});}
    sort(hits.begin(),hits.end());vector<int>tails,index,parent(hits.size(),-1);
    for(int i=0;i<(int)hits.size();i++){
        int k=lower_bound(tails.begin(),tails.end(),hits[i].second)-tails.begin();
        if(k>0)parent[i]=index[k-1];
        if(k==(int)tails.size()){tails.push_back(hits[i].second);index.push_back(i);}else{tails[k]=hits[i].second;index[k]=i;}
    }
    if(tails.size()<(size_t)max(8,min(n,m)/200))return center;
    vector<pair<int,int>>anchors;
    for(int i=index.back();i>=0;i=parent[i])anchors.push_back(hits[i]);
    reverse(anchors.begin(),anchors.end());
    vector<pair<int,int>> expanded{{0,0}};
    for(auto[x,y]:anchors){if(x-5>=expanded.back().first&&y-5>=expanded.back().second)expanded.push_back({x-5,y-5});expanded.push_back({x,y});}
    expanded.push_back({n,m});anchors.swap(expanded);
    for(int k=1;k<(int)anchors.size();k++){
        auto[x,y]=anchors[k-1];auto[u,v]=anchors[k];
        for(int i=x;i<=u;i++)center[i]=u==x?v:y+(long long)(i-x)*(v-y)/(u-x);
    }return center;
}
Aln merge_profile(const Aln&a,const Aln&b) {
    int n=a.len(),m=b.len();auto pa=make_profile(a),pb=make_profile(b);
    // A diagonal corridor bounds memory/work for exceptionally long profiles.
    int band=(size_t)n*m>profile_cell_budget?max(64,(int)(profile_cell_budget/max(n,1))):max(n,m)+1;
    vector<int>lo(n+1),hi(n+1);vector<size_t>base(n+2);
    vector<int>centers;if(band<max(n,m))centers=corridor_centers(pa,pb);
    for(int i=0;i<=n;i++){
        int center=centers.empty()?(n?(long long)i*m/n:0):centers[i];
        lo[i]=max(0,center-band);hi[i]=min(m,center+band);
        if(i==0){lo[i]=0;hi[i]=m;}if(i==n){lo[i]=0;hi[i]=m;}
    }
    if(!centers.empty())for(int i=1;i<=n;i++)hi[i-1]=max(hi[i-1],centers[i]);
    for(int i=0;i<=n;i++){
        base[i+1]=base[i]+hi[i]-lo[i]+1;
    }
    vector<uint8_t>trace(base[n+1]);
    vector<float>pm(m+1,NEG),px(m+1,NEG),py(m+1,NEG),cm(m+1,NEG),cx(m+1,NEG),cy(m+1,NEG);
    pm[0]=0;
    for(int j=1;j<=hi[0];j++){py[j]=-profile_open-(j-1)*.05f;trace[base[0]+j]=2|16;}
    for(int i=1;i<=n;i++){
        int left=lo[i],right=hi[i];
        // Only the current corridor is written; boundary sentinels block stale cells.
        if(left>0)cm[left-1]=cx[left-1]=cy[left-1]=NEG;
        for(int j=left;j<=right;j++){
            size_t ix=base[i]+j-left;
            cm[j]=cx[j]=cy[j]=NEG;
            if(j==0){cx[j]=-profile_open-(i-1)*.05f;trace[ix]=1|8;continue;}
            float d=NEG;uint8_t t=0;
            if(j-1>=lo[i-1]&&j-1<=hi[i-1]) {
                d=pm[j-1];if(px[j-1]>d){d=px[j-1];t=1;}if(py[j-1]>d){d=py[j-1];t=2;}
            }
            float s=0;for(int x=0;x<21;x++)s+=pa[i-1].f[x]*pb[j-1].score[x];
            if(profile_log>0)s=logf(max(s,1e-20f))/profile_log;
            float occ=pa[i-1].occ*pb[j-1].occ;
            cm[j]=d+(s-profile_shift)*occ;
            if(j>=lo[i-1]&&j<=hi[i-1]) {
                float o=profile_open*pa[i-1].occ*(.2f+.8f*pb[j-1].opening);
                float ext=j==m?.05f:profile_extend*pa[i-1].occ;
                cx[j]=pm[j]-o;float ex=px[j]-ext;if(ex>cx[j]){cx[j]=ex;t|=8;}
            }
            float o=profile_open*pb[j-1].occ*(.2f+.8f*pa[i-1].opening);
            float ext=i==n?.05f:profile_extend*pb[j-1].occ;
            cy[j]=cm[j-1]-o;float ex=cy[j-1]-ext;if(ex>cy[j]){cy[j]=ex;t|=16;}
            trace[ix]=t;
        }
        pm.swap(cm);px.swap(cx);py.swap(cy);
    }
    int state=0;if(px[m]>pm[m])state=1;if(py[m]>max(pm[m],px[m]))state=2;
    int i=n,j=m;vector<uint8_t>ops;
    while(i||j){
        if(i==0){ops.push_back(2);--j;continue;}if(j==0){ops.push_back(1);--i;continue;}
        uint8_t t=trace[base[i]+j-lo[i]];ops.push_back(state);
        if(state==0){--i;--j;state=t&3;}else if(state==1){--i;state=t&8?1:0;}else{--j;state=t&16?2:0;}
    }
    reverse(ops.begin(),ops.end());return merge_path(a,b,ops);
}
vector<vector<float>> kmer_distances() {
    int n=seqs.size();vector<vector<int>>km(n);
    // Exact triplets and reduced-alphabet four-mers provide complementary signals.
    const int group[21]={0,1,2,2,3,2,2,0,1,4,4,1,4,5,6,7,7,5,5,4,8};
    for(int s=0;s<n;s++){
        const auto&a=seqs[s].a;
        for(int j=2;j<(int)a.size();j++)km[s].push_back(a[j-2]*441+a[j-1]*21+a[j]);
        for(int j=3;j<(int)a.size();j++)km[s].push_back(10000+((group[a[j-3]]*9+group[a[j-2]])*9+group[a[j-1]])*9+group[a[j]]);
        sort(km[s].begin(),km[s].end());
        vector<int>capped;for(int word:km[s])if(capped.size()<2||capped[capped.size()-2]!=word)capped.push_back(word);km[s].swap(capped);
    }
    vector<vector<float>>d(n,vector<float>(n));
    #pragma omp parallel for schedule(dynamic)
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){
        const auto&a=km[i],&b=km[j];size_t x=0,y=0;int count=0;
        while(x<a.size()&&y<b.size()){if(a[x]==b[y]){++count;++x;++y;}else if(a[x]<b[y])++x;else ++y;}
        float norm=sqrt((float)max((size_t)1,a.size())*max((size_t)1,b.size()));
        d[i][j]=d[j][i]=1-count/norm;
    }
    return d;
}
Aln progressive_profile(const vector<vector<float>>&original) {
    int n=seqs.size();vector<vector<float>>d(2*n,vector<float>(2*n,1));
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)d[i][j]=original[i][j];
    vector<Aln>aln(2*n);vector<int>active,size(2*n);
    for(int i=0;i<n;i++){aln[i]=singleton(i);active.push_back(i);size[i]=1;}
    for(int z=n;z<2*n-1;z++) {
        float best=1e30;int ai=0,bi=1;
        for(int i=0;i<(int)active.size();i++)for(int j=i+1;j<(int)active.size();j++)
            if(d[active[i]][active[j]]<best){best=d[active[i]][active[j]];ai=i;bi=j;}
        int a=active[ai],b=active[bi];size[z]=size[a]+size[b];
        aln[z]=merge_profile(aln[a],aln[b]);aln[a]=Aln();aln[b]=Aln();
        for(int v:active)d[z][v]=d[v][z]=(d[a][v]*size[a]+d[b][v]*size[b])/size[z];
        active.erase(active.begin()+bi);active.erase(active.begin()+ai);active.push_back(z);
    }
    return move(aln[2*n-2]);
}
struct Projection {vector<int> main;vector<vector<int>> ins;};
Aln align_large(int requested_reps=48,int query_links=4,int profile_iterations=4) {
    int n=seqs.size();auto d=kmer_distances();
    vector<int>order(n);iota(order.begin(),order.end(),0);
    vector<int>lengths;for(auto&s:seqs)lengths.push_back(s.s.size());sort(lengths.begin(),lengths.end());
    int median=lengths[n/2];
    int k=min(n,requested_reps);
    // Keep the all-pairs backbone budget bounded on unusually long families.
    while(k>8 && (double)k*k*median*median>6e8)--k;
    vector<int>chosen;vector<bool>used(n);vector<float>nearest(n,1e30);
    int first=0;float best=1e30;
    for(int i=0;i<n;i++)if(seqs[i].s.size()>=median*.5&&seqs[i].s.size()<=median*2.) {
        float sum=accumulate(d[i].begin(),d[i].end(),0.f);
        if(sum<best){best=sum;first=i;}
    }
    int next=first;
    for(int t=0;t<k;t++) {
        chosen.push_back(next);used[next]=true;
        for(int i=0;i<n;i++)nearest[i]=min(nearest[i],d[next][i]);
        best=-1;
        for(int i=0;i<n;i++)if(!used[i]) {
            // Extreme-length outliers remain alignable, but do not dominate selection.
            float ratio=(seqs[i].s.size()+1.f)/(median+1.f);
            float value=nearest[i]*min(1.f,min(ratio*2,2/ratio));
            if(value>best){best=value;next=i;}
        }
    }
    order=chosen;for(int i=0;i<n;i++)if(!used[i])order.push_back(i);
    vector<Seq>ordered;for(int i:order)ordered.push_back(move(seqs[i]));seqs.swap(ordered);
    vector<vector<float>>nd(n,vector<float>(n));for(int i=0;i<n;i++)for(int j=0;j<n;j++)nd[i][j]=d[order[i]][order[j]];d.swap(nd);nd.clear();
    // Inverse local density weights reduce domination by many near-identical rows.
    seqweight.assign(n,1);
    for(int i=0;i<n;i++){float density=0;for(int j=0;j<n;j++)density+=powf(max(0.f,1-d[i][j]),4);seqweight[i]=1/sqrt(max(1.f,density));}
    Aln backbone=align_cons(k);int L=backbone.len();
    vector<int>backrow(k);vector<vector<int>>pos(k);
    for(int r=0;r<k;r++){backrow[backbone.ids[r]]=r;pos[backbone.ids[r]]=positions(backbone.r[r],seqs[backbone.ids[r]].s.size());}
    vector<Projection>proj(n-k);
    int links=max(1,min(k,query_links));
    links=min(links,max(1,(int)(1e9/max(1.0,(double)n*median*median))));
    #pragma omp parallel for schedule(dynamic)
    for(int id=k;id<n;id++) {
        int qlen=seqs[id].s.size();vector<int>near(k);iota(near.begin(),near.end(),0);
        sort(near.begin(),near.end(),[&](int a,int b){return d[id][a]<d[id][b];});
        vector<uint8_t>ops;
        if((size_t)qlen*L<=16000000) {
            vector<float>scores((size_t)L*qlen);float totalweight=0;
            for(int t=0;t<links;t++) {
                int r=near[t];Sparse p=posterior(r,id);
                float confidence=0;
                for(int i=0;i<p.n;i++){float mx=0;for(int u=p.ptr[i];u<p.ptr[i+1];u++)mx=max(mx,p.e[u].p);confidence+=mx;}
                confidence=min(1.f,confidence/max(1,min(p.n,p.m)));
                float weight=powf(max(confidence,.01f),link_weight_power);totalweight+=weight;
                for(int i=0;i<p.n;i++)for(int z=p.ptr[i];z<p.ptr[i+1];z++)scores[(size_t)pos[r][i]*qlen+p.e[z].j]+=weight*p.e[z].p;
                if(link_weight_power>0&&t==0&&confidence>.9f)break;
            }
            ops=query_open>0?decode_affine(L,qlen,scores,query_open*totalweight):decode_mea(L,qlen,scores);
        } else {
            Aln merged=merge_profile(backbone,singleton(id));
            int r=0;while(merged.ids[r]!=id)++r;
            for(int c=0;c<merged.len();c++) {
                bool old=false;for(int x=0;x<k;x++)if(merged.r[x][c]>=0){old=true;break;}
                ops.push_back(old?(merged.r[r][c]>=0?0:1):2);
            }
        }
        auto&p=proj[id-k];p.main.assign(L,-1);p.ins.resize(L+1);int i=0,j=0;
        for(int op:ops){if(op==2)p.ins[i].push_back(j++);else{if(op==0)p.main[i]=j++;++i;}}
    }
    vector<int>slots(L+1);
    for(auto&p:proj)for(int i=0;i<=L;i++)slots[i]=max(slots[i],(int)p.ins[i].size());
    int width=L+accumulate(slots.begin(),slots.end(),0);
    Aln out;out.ids.resize(n);iota(out.ids.begin(),out.ids.end(),0);out.r.resize(n);
    for(int id=0;id<n;id++){
        auto&row=out.r[id];row.reserve(width);
        for(int c=0;c<=L;c++) {
            if(id<k)row.insert(row.end(),slots[c],-1);
            else {
                const auto&ins=proj[id-k].ins[c];
                if(c==0)row.insert(row.end(),slots[c]-ins.size(),-1);
                row.insert(row.end(),ins.begin(),ins.end());
                if(c!=0)row.insert(row.end(),slots[c]-ins.size(),-1);
            }
            if(c<L)row.push_back(id<k?backbone.r[backrow[id]][c]:proj[id-k].main[c]);
        }
    }
    // Split by nearby sequence groups, then by random partitions to repair insertion placement.
    mt19937 rng(71);
    for(int it=0;it<profile_iterations;it++) {
        vector<int>a,b;
        if(it%2==0) {
            int seed=rng()%n;vector<pair<float,int>>rank;
            for(int r=0;r<n;r++)rank.push_back({d[seed][out.ids[r]],r});
            sort(rank.begin(),rank.end());
            int split=max(1,n/3);for(int j=0;j<n;j++)(j<split?a:b).push_back(rank[j].second);
        }else for(int r=0;r<n;r++)((rng()&1)?a:b).push_back(r);
        if(!a.empty()&&!b.empty())out=merge_profile(extract(out,a),extract(out,b));
    }
    return out;
}

Sparse posterior_long(int ai,int bi) {
    Aln a=merge_profile(singleton(ai),singleton(bi));
    Sparse p(seqs[ai].s.size(),seqs[bi].s.size());
    int r=0;for(int c=0;c<a.len();c++)if(a.r[0][c]>=0) {
        p.ptr[r++]=p.e.size();if(a.r[1][c]>=0)p.e.push_back({a.r[1][c],.8f});
    }p.ptr[p.n]=p.e.size();return p;
}

vector<uint8_t> decode_affine(int n,int m,const vector<float>&scores,float opening) {
    int w=m+1;vector<float>h(w),x(w,NEG),cur(w);vector<uint8_t>trace((size_t)(n+1)*w);
    for(int j=1;j<=m;j++)trace[j]=2|16;
    for(int i=1;i<=n;i++) {
        cur[0]=0;x[0]=0;float y=NEG;trace[(size_t)i*w]=1|8;
        for(int j=1;j<=m;j++) {
            uint8_t t=0;float openx=j==m?0:opening,openy=i==n?0:opening;
            if(x[j]>h[j]-openx)t|=8;else x[j]=h[j]-openx;
            if(y>cur[j-1]-openy)t|=16;else y=cur[j-1]-openy;
            float best=h[j-1]+scores[(size_t)(i-1)*m+j-1];
            if(x[j]>best){best=x[j];t|=1;}if(y>best){best=y;t=(t&~3)|2;}
            cur[j]=best;trace[(size_t)i*w+j]=t;
        }
        h.swap(cur);
    }
    vector<uint8_t>ops;int i=n,j=m,state=0;
    while(i||j){uint8_t t=trace[(size_t)i*w+j];int op=state?state:t&3;ops.push_back(op);if(op==0){--i;--j;state=0;}else if(op==1){--i;state=t&8?1:0;}else{--j;state=t&16?2:0;}}
    reverse(ops.begin(),ops.end());return ops;
}
