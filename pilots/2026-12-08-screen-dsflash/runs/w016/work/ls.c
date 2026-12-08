#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 33
#define NP 528
#define DIM 65

static int p[N], cnt[N+1][DIM], distinct;
static unsigned int used[N+1][DIM];
static int vst[40][200];
static int bestp[N]; static const char*outp;
static unsigned long long rs;

static inline unsigned long long xr(void){unsigned long long x=rs;x^=x<<13;x^=x>>7;x^=x<<17;rs=x;return x;}
static inline int rnd(int n){return (int)(xr()%(unsigned)n);}
static inline double rndd(void){return (double)(xr()>>11)*(1.0/9007199254740992.0);}
static inline void incp(int i,int j){int dx=j-i,D=p[j]-p[i]+32;if(cnt[dx][D]++==0)distinct++;}
static inline void decp(int i,int j){int dx=j-i,D=p[j]-p[i]+32;if(--cnt[dx][D]==0)distinct--;}
static void rebuild(void){int i,j;memset(cnt,0,sizeof(cnt));distinct=0;for(i=0;i<N;i++)for(j=i+1;j<N;j++)incp(i,j);}
static void save(void){FILE*f=fopen(outp,"w");int i;for(i=0;i<N;i++)fprintf(f,"%d ",p[i]);fprintf(f,"\n");fclose(f);}

static int K,cl[40],Cis[N],ass[40];
static int bound,bviol,bestviol,curnodes,nodecap,found;
static int cx[40]; static int assignv[N]; static int fr[40];

static void dfs(int d){
    int a,b;
    if(curnodes>nodecap) return;
    if(bviol>=bestviol) return;
    if(d==K){ bestviol=bviol; for(a=0;a<K;a++) cx[a]=ass[a]; found=1; return; }
    int cand[40],nc=0;
    for(a=0;a<K;a++) if(!assignv[fr[a]]) cand[nc++]=fr[a];
    for(a=nc-1;a>0;a--){int t=rnd(a+1);int tmp=cand[a];cand[a]=cand[t];cand[t]=tmp;}
    for(a=0;a<nc;a++){
        int r=cand[a], c=cl[d];
        int viol=bviol, nadd=0; int *stk=vst[d];
        for(b=0;b<d;b++){
            int c2=cl[b],r2=ass[b];
            int dx= c>c2? c-c2:c2-c; int dy= c>c2? r-r2:r2-r; int D=dy+32;
            used[dx][D]++; stk[nadd++]=dx*100+D;
            if(cnt[dx][D]+used[dx][D]>1) viol++;
        }
        for(b=0;b<N;b++){
            if(Cis[b]) continue;
            int i2=b, r2=p[b];
            int dx= c>i2? c-i2:i2-c; int dy= c>i2? r-r2:r2-r; int D=dy+32;
            used[dx][D]++; stk[nadd++]=dx*100+D;
            if(cnt[dx][D]+used[dx][D]>1) viol++;
        }
        curnodes++;
        if(viol<bestviol){
            int sv=bviol; bviol=viol;
            assignv[r]=1; ass[d]=r;
            dfs(d+1);
            assignv[r]=0; bviol=sv;
        }
        for(b=0;b<nadd;b++){int e=stk[b];used[e/100][e%100]--;}
    }
}
static void remC(void){int a,b;for(a=0;a<N;a++)for(b=a+1;b<N;b++) if(Cis[a]||Cis[b]) decp(a,b);}
static void addC(void){int a,b;for(a=0;a<N;a++)for(b=a+1;b<N;b++) if(Cis[a]||Cis[b]) incp(a,b);}

int main(int argc,char**argv){
    double tlim=argc>1?atof(argv[1]):10.0; long seed=argc>2?atol(argv[2]):1;
    outp=argc>3?argv[3]:"/work/ls_best.txt";
    int kmin=argc>4?atoi(argv[4]):6, kmax=argc>5?atoi(argv[5]):9;
    nodecap=argc>6?atoi(argv[6]):20000;
    const char*inp=argc>7?argv[7]:"/work/sol503.txt";
    rs=(unsigned long long)seed*2862933555777941757ULL+3037000493ULL; if(!rs)rs=88172645463325252ULL;
    FILE*f=fopen(inp,"r"); int i; for(i=0;i<N;i++) if(fscanf(f,"%d",&p[i])!=1){fprintf(stderr,"read fail\n");return 1;} fclose(f);
    rebuild(); save();
    int bests=distinct; memcpy(bestp,p,sizeof(p));
    fprintf(stderr,"start %d\n",distinct);
    clock_t t0=clock(); long it=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<tlim){
        it++;
        int cur_excess=NP-distinct;
        if(cur_excess==0) break;
        int bad[N],nb=0; int a,b;
        for(a=0;a<N;a++) Cis[a]=0;
        for(a=0;a<N;a++)for(b=a+1;b<N;b++){int dx=b-a,D=p[b]-p[a]+32;if(cnt[dx][D]>1){if(!Cis[a]){Cis[a]=1;bad[nb++]=a;}if(!Cis[b]){Cis[b]=1;bad[nb++]=b;}}}
        int kk=kmin+rnd(kmax-kmin+1);
        int Ci2[N]; for(a=0;a<N;a++)Ci2[a]=0;
        int nch=0;
        while(nch<kk && nch<nb){int c=bad[rnd(nb)];if(!Ci2[c]){Ci2[c]=1;cl[nch++]=c;}}
        while(nch<kk){int c=rnd(N);if(!Ci2[c]){Ci2[c]=1;cl[nch++]=c;}}
        K=nch;
        for(a=0;a<N;a++) Cis[a]=Ci2[a];
        int removed=0;
        for(a=0;a<N;a++)for(b=a+1;b<N;b++) if(Cis[a]||Cis[b]) removed++;
        remC();
        int ex_fixed=(NP-removed)-distinct;
        int bnd=cur_excess-ex_fixed-1;
        if(bnd>10) bnd=10;
        if(bnd>=0){
            bound=bnd; bestviol=bound+1; found=0; curnodes=0; bviol=0;
            for(a=0;a<N;a++) assignv[a]=0;
            for(a=0;a<K;a++) fr[a]=p[cl[a]];
            for(a=K-1;a>0;a--){int t=rnd(a+1);int tmp=cl[a];cl[a]=cl[t];cl[t]=tmp;}
            dfs(0);
            if(found && found){
                for(a=0;a<N;a++) if(Cis[a]){}
                for(a=0;a<K;a++) p[cl[a]]=cx[a];
            }
        }
        addC();
        if(distinct>bests){bests=distinct;memcpy(bestp,p,sizeof(p));save();fprintf(stderr,"%d (%ld)\n",bests,it);fflush(stderr);}
        if((xr()%8)==0){ /* random swap kick */
            int x=rnd(N),y=rnd(N); if(x!=y){
                int Ci3[N]; for(a=0;a<N;a++)Ci3[a]=0; Ci3[x]=1;Ci3[y]=1;
                int Csave[N]; for(a=0;a<N;a++)Csave[a]=Cis[a];
                for(a=0;a<N;a++)Cis[a]=Ci3[a];
                remC(); int t=p[x];p[x]=p[y];p[y]=t; addC();
                for(a=0;a<N;a++)Cis[a]=0;
                if(distinct>bests){bests=distinct;memcpy(bestp,p,sizeof(p));save();}
            }
        }
    }
    fprintf(stderr,"iters %ld best %d\n",it,bests);
    return 0;
}
