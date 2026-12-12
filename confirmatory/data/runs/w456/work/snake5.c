#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define D0 7
#define D1 8
#define D2 9
#define N (D0*D1*D2)

static int nx[N][6];
static int cnt[N];
static int pos[N];
static int arr[2*N+8];
static int lo, hi, len;

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()% (unsigned long long)n); }

static int bestlen = 0;
static int bestarr[N];
static int curlen = 0;
static int curarr[N];

static inline int id(int x,int y,int z){ return (x*D1+y)*D2+z; }

static void setup(void){
    int x,y,z;
    for(x=0;x<D0;x++)for(y=0;y<D1;y++)for(z=0;z<D2;z++){
        int v=id(x,y,z), k=0;
        nx[v][k++]=id((x+1)%D0,y,z);
        nx[v][k++]=id((x+D0-1)%D0,y,z);
        nx[v][k++]=id(x,(y+1)%D1,z);
        nx[v][k++]=id(x,(y+D1-1)%D1,z);
        nx[v][k++]=id(x,y,(z+1)%D2);
        nx[v][k++]=id(x,y,(z+D2-1)%D2);
    }
    memset(pos,-1,sizeof pos);
    memset(cnt,0,sizeof cnt);
}

static inline void push_front(int v){
    lo--; arr[lo]=v; pos[v]=lo; len++;
    for(int i=0;i<6;i++) cnt[nx[v][i]]++;
}
static inline void push_back(int v){
    arr[hi]=v; pos[v]=hi; hi++; len++;
    for(int i=0;i<6;i++) cnt[nx[v][i]]++;
}
static inline void pop_front(void){
    int v=arr[lo]; pos[v]=-1; lo++; len--;
    for(int i=0;i<6;i++) cnt[nx[v][i]]--;
}
static inline void pop_back(void){
    int v=arr[hi-1]; pos[v]=-1; hi--; len--;
    for(int i=0;i<6;i++) cnt[nx[v][i]]--;
}
static inline int freecount(int v){
    int f=0;
    for(int i=0;i<6;i++){ if(cnt[nx[v][i]]==0) f++; }
    return f;
}
static void reset_path(void){
    while(len>0) pop_back();
    lo=hi=N+4;
}
static void save_best(void){ bestlen=len; for(int i=0;i<len;i++) bestarr[i]=arr[lo+i]; }
static void load_arr(const int*a,int n){ reset_path(); for(int i=0;i<n;i++) push_back(a[i]); }

static void grow(void){
    for(;;){
        int cands[16]; int nc=0; int minf=1000;
        int ends[2]; ends[0]=arr[lo]; ends[1]=arr[hi-1];
        for(int e=0;e<2;e++){
            int v=ends[e];
            for(int i=0;i<6;i++){
                int w=nx[v][i];
                if(pos[w]<0 && cnt[w]==1){
                    int f=freecount(w);
                    if(f<minf){ minf=f; nc=0; cands[nc++]=w; }
                    else if(f==minf) cands[nc++]=w;
                }
            }
        }
        if(nc==0) return;
        int w=cands[rndi(nc)];
        int front=0, back=0;
        for(int i=0;i<6;i++){ if(nx[arr[lo]][i]==w) front=1; if(nx[arr[hi-1]][i]==w) back=1; }
        if(front && back){ if(rnd()&1) push_front(w); else push_back(w); }
        else if(front) push_front(w);
        else if(back) push_back(w);
        else return;
    }
}

static long long nodes_left;
static int localbest; static int localarr[N];

static void dfs(void){
    if(len>localbest){
        localbest=len;
        for(int i=0;i<len;i++) localarr[i]=arr[lo+i];
    }
    if(nodes_left<=0) return;
    nodes_left--;
    int cand[16]; int key[16]; int nc=0;
    int ends[2]; ends[0]=arr[lo]; ends[1]=arr[hi-1];
    for(int e=0;e<2;e++){
        int v=ends[e];
        for(int i=0;i<6;i++){
            int w=nx[v][i];
            if(pos[w]<0 && cnt[w]==1){
                cand[nc]=w; key[nc]=freecount(w)*4 + rndi(3); nc++;
            }
        }
    }
    if(nc==0) return;
    for(int i=1;i<nc;i++){
        int k=key[i], c=cand[i], j=i-1;
        while(j>=0 && key[j]>k){ key[j+1]=key[j]; cand[j+1]=cand[j]; j--; }
        key[j+1]=k; cand[j+1]=c;
    }
    for(int t=0;t<nc;t++){
        int w=cand[t];
        int front=0, back=0;
        for(int i=0;i<6;i++){ if(nx[arr[lo]][i]==w) front=1; if(nx[arr[hi-1]][i]==w) back=1; }
        if(front){ push_front(w); dfs(); pop_front(); }
        else if(back){ push_back(w); dfs(); pop_back(); }
    }
}

static void write_file(const char*path){
    FILE*f=fopen(path,"w");
    for(int i=0;i<bestlen;i++){
        int v=bestarr[i];
        fprintf(f,"%d %d %d\n", v/(D1*D2), (v/D2)%D1, v%D2);
    }
    fclose(f);
}

static int load_file(const char*path,int*out){
    FILE*f=fopen(path,"r");
    if(!f) return 0;
    int n=0,x,y,z;
    while(n<N && fscanf(f,"%d %d %d",&x,&y,&z)==3){ out[n++]=id(x,y,z); }
    fclose(f);
    return n;
}

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 30.0;
    long long seed = argc>2? atoll(argv[2]) : 12345;
    const char* out = argc>3? argv[3] : "/work/best.txt";
    const char* in  = argc>4? argv[4] : "";
    int prof = argc>5? atoi(argv[5]) : 0;
    rs = 88172645463325252ULL ^ (unsigned long long)(seed*2654435761ULL+12345ULL);
    for(int i=0;i<50;i++) rnd();
    setup();
    clock_t t0=clock();
    int warm = in[0]? load_file(in,bestarr) : 0;
    if(warm>2){ bestlen=warm; }
    else {
        for(int r=0;r<5;r++){ reset_path(); push_back(rndi(N)); grow(); if(len>bestlen) save_best(); }
    }
    curlen=bestlen; for(int i=0;i<bestlen;i++) curarr[i]=bestarr[i];
    fprintf(stderr,"start %d\n",bestlen);
    long long iter=0; long long lastimp=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        iter++;
        int stag = (int)(iter-lastimp);
        long long budget;
        int mt = rndi(100);
        if(prof==1){
            int i = rndi(curlen);
            int L = (rndi(2)? 8+rndi(40) : 8+rndi(curlen-8));
            if(i+L > curlen) L = curlen - i;
            if(L<2) L=2;
            load_arr(curarr+i, L);
            nodes_left = 20000 + rndi(150000);
            localbest = len;
            for(int q=0;q<len;q++) localarr[q]=arr[lo+q];
            dfs();
            if(localbest>bestlen){ lastimp=iter; bestlen=localbest; for(int q=0;q<localbest;q++) bestarr[q]=localarr[q]; write_file(out); fprintf(stderr,"iter %lld best %d (t=%.1f)\n",iter,bestlen,(double)(clock()-t0)/CLOCKS_PER_SEC); }
            if(localbest >= curlen - 1){ curlen=localbest; for(int q=0;q<localbest;q++) curarr[q]=localarr[q]; }
            continue;
        }
        if(prof==2){
            int i = rndi(curlen);
            int L = 5 + rndi(21);
            if(i+L > curlen) L = curlen - i;
            if(L<2) L=2;
            load_arr(curarr+i, L);
            nodes_left = 30000 + rndi(170000);
            localbest = len;
            for(int q=0;q<len;q++) localarr[q]=arr[lo+q];
            dfs();
            if(localbest>bestlen){ lastimp=iter; bestlen=localbest; for(int q=0;q<localbest;q++) bestarr[q]=localarr[q]; write_file(out); fprintf(stderr,"iter %lld best %d (t=%.1f)\n",iter,bestlen,(double)(clock()-t0)/CLOCKS_PER_SEC); }
            if(localbest >= curlen - 1){ curlen=localbest; for(int q=0;q<localbest;q++) curarr[q]=localarr[q]; }
            continue;
        }
        if(mt < 45 || curlen < 30){
            load_arr(curarr,curlen);
            int Kmax = 4 + rndi(20);
            if(stag > 300) Kmax = 6 + rndi(40);
            int K = 1 + rndi(Kmax);
            int endsel = rndi(2);
            int k=0;
            while(k<K && len>2){ if(endsel) pop_back(); else pop_front(); k++; }
            budget = 200 + rndi(3000);
        } else {
            int i = rndi(curlen);
            int L;
            if(rndi(2)) L = 8 + rndi(40); else L = 8 + rndi(curlen-8);
            if(i+L > curlen) L = curlen - i;
            if(L<2) L=2;
            load_arr(curarr+i, L);
            budget = 400 + rndi(8000);
        }
        if(stag>300) budget = 2000 + rndi(80000);
        nodes_left = budget;
        localbest = len;
        for(int i=0;i<len;i++) localarr[i]=arr[lo+i];
        dfs();
        if(localbest>bestlen){
            lastimp=iter;
            bestlen=localbest;
            for(int i=0;i<localbest;i++) bestarr[i]=localarr[i];
            write_file(out);
            fprintf(stderr,"iter %lld best %d (t=%.1f)\n",iter,bestlen,(double)(clock()-t0)/CLOCKS_PER_SEC);
        }
        int r100=rndi(100);
        int tol = r100<15? 1 : (r100<19? 2 : 0);
        if(localbest >= curlen - tol){
            curlen=localbest;
            for(int i=0;i<localbest;i++) curarr[i]=localarr[i];
        }
        if(stag>3000 || ((iter&2047)==0 && rndi(4)==0)){
            curlen=bestlen; for(int i=0;i<bestlen;i++) curarr[i]=bestarr[i];
            if(stag>3000){ lastimp=iter; }
        }
    }
    fprintf(stderr,"DONE iters=%lld best=%d\n",iter,bestlen);
    write_file(out);
    printf("BEST %d\n",bestlen);
    return 0;
}
