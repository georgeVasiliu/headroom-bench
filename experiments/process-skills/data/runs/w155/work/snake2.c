#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

static int adj[N][6];

static int idx(int x,int y,int z){return (x*NY+y)*NZ+z;}
static void dec(int i,int*x,int*y,int*z){*z=i%NZ;i/=NZ;*y=i%NY;*x=i/NY;}

#define BUFSZ 1024
#define MASK (BUFSZ-1)
static int buf[BUFSZ];
static int head, plen;
static int pos[N];

static unsigned long long rs;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned long long)n);}
static inline double rndd(void){return (rnd()>>11)*(1.0/9007199254740992.0);}

#define V(i) buf[((head)+(i))&MASK]
#define REL(v) (((pos[v])-(head))&MASK)

static int bestbuf[BUFSZ];
static int bestlen=0;
static const char* outfile="best.txt";

static void savebest(void){
    FILE*f=fopen(outfile,"w");
    for(int i=0;i<bestlen;i++){
        int x,y,z; dec(bestbuf[i],&x,&y,&z);
        fprintf(f,"%d %d %d\n",x,y,z);
    }
    fclose(f);
}
static void record(void){
    if(plen>bestlen){bestlen=plen;for(int i=0;i<plen;i++)bestbuf[i]=V(i);savebest();}
}

static void build(void){
    for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
        int i=idx(x,y,z),k=0;
        adj[i][k++]=idx((x+1)%NX,y,z);
        adj[i][k++]=idx((x+NX-1)%NX,y,z);
        adj[i][k++]=idx(x,(y+1)%NY,z);
        adj[i][k++]=idx(x,(y+NY-1)%NY,z);
        adj[i][k++]=idx(x,y,(z+1)%NZ);
        adj[i][k++]=idx(x,y,(z+NZ-1)%NZ);
    }
}

static void init_path(void){
    for(int i=0;i<N;i++)pos[i]=-1;
    head=256; plen=0;
    int s=rndi(N);
    buf[head]=s; pos[s]=head; plen=1;
}
static void set_path(const int* a,int n){
    for(int i=0;i<N;i++)pos[i]=-1;
    head=256; plen=n;
    for(int i=0;i<n;i++){int s=(head+i)&MASK;buf[s]=a[i];pos[a[i]]=s;}
}

/* number of valid extensions of endpoint e given current path (excluding vertex e itself) */
static int count_ext(int e){
    int c=0;
    for(int k=0;k<6;k++){
        int u=adj[e][k];
        if(pos[u]>=0) continue;
        int ok=1;
        for(int t=0;t<6;t++){int w=adj[u][t]; if(w!=e && pos[w]>=0){ok=0;break;}}
        if(ok)c++;
    }
    return c;
}
static int try_extend(void){
    int front = rndi(2);
    int e = front?V(0):V(plen-1);
    int cand[6],nc=0;
    for(int k=0;k<6;k++){
        int u=adj[e][k];
        if(pos[u]>=0) continue;
        int ok=1;
        for(int t=0;t<6;t++){int w=adj[u][t]; if(w!=e && pos[w]>=0){ok=0;break;}}
        if(ok) cand[nc++]=u;
    }
    if(nc==0) return 0;
    int u=cand[rndi(nc)];
    if(front){head=(head-1)&MASK;buf[head]=u;pos[u]=head;plen++;}
    else{int s=(head+plen)&MASK;buf[s]=u;pos[u]=s;plen++;}
    return 1;
}
static void greedy_fill(void){ while(try_extend()); }

/* insertion: free vertex u adjacent to exactly two consecutive path vertices */
static int try_insert(void){
    int start=rndi(N);
    for(int t=0;t<N;t++){
        int u=(start+t)%N;
        if(pos[u]>=0) continue;
        int a=-1,b=-1,cnt=0;
        for(int k=0;k<6;k++){
            int w=adj[u][k];
            if(pos[w]>=0){ if(cnt==0)a=REL(w); else if(cnt==1)b=REL(w); cnt++; if(cnt>2)break; }
        }
        if(cnt!=2) continue;
        if(a>b){int tmp=a;a=b;b=tmp;}
        if(b!=a+1) continue;
        /* insert u between positions a and b : shift tail b..plen-1 right by one */
        for(int i=plen-1;i>=b;i--){int s=(head+i+1)&MASK;int w=buf[(head+i)&MASK];buf[s]=w;pos[w]=s;}
        int s=(head+b)&MASK; buf[s]=u; pos[u]=s; plen++;
        return 1;
    }
    return 0;
}
static void greedy_fill_full(void){ while(try_extend()||try_insert()); }

static int mu, mj, mnrem, moldplen;
static int mrem[BUFSZ];

static void do_front(void){
    mu=-1; mnrem=0; moldplen=plen;
    int e=V(0);
    int u=adj[e][rndi(6)];
    if(pos[u]>=0) return;
    mu=u;
    int j=-1;
    for(int t=0;t<6;t++){int w=adj[u][t]; if(pos[w]>=0){int r=REL(w); if(r>j)j=r;}}
    mj=j;
    if(j<0){head=(head-1)&MASK;buf[head]=u;pos[u]=head;plen++;}
    else{
        mnrem=j;
        for(int i=0;i<j;i++){int w=buf[(head+i)&MASK];mrem[i]=w;pos[w]=-1;}
        int s=(head+j-1)&MASK; buf[s]=u; pos[u]=s; head=s; plen=plen-j+1;
    }
}
static void undo_front(void){
    if(mu<0)return;
    int u=mu;
    if(mj<0){pos[u]=-1;head=(head+1)&MASK;plen--;return;}
    int j=mj; int nh=(head-(j-1))&MASK;
    for(int i=0;i<j;i++){int s=(nh+i)&MASK;buf[s]=mrem[i];pos[mrem[i]]=s;}
    pos[u]=-1;head=nh;plen=moldplen;
}
static void do_back(void){
    mu=-1; mnrem=0; moldplen=plen;
    int e=V(plen-1);
    int u=adj[e][rndi(6)];
    if(pos[u]>=0) return;
    mu=u;
    int j=plen;
    for(int t=0;t<6;t++){int w=adj[u][t]; if(pos[w]>=0){int r=REL(w); if(r<j)j=r;}}
    mj=j;
    if(j>=plen){int s=(head+plen)&MASK;buf[s]=u;pos[u]=s;plen++;}
    else{
        int nrem=plen-j-1; mnrem=nrem;
        for(int i=0;i<nrem;i++){int w=buf[(head+j+1+i)&MASK];mrem[i]=w;pos[w]=-1;}
        int s=(head+j+1)&MASK; buf[s]=u; pos[u]=s; plen=j+2;
    }
}
static void undo_back(void){
    if(mu<0)return;
    int u=mu;
    if(mj>=moldplen){pos[u]=-1;plen--;return;}
    int j=mj,nrem=mnrem;
    for(int i=0;i<nrem;i++){int s=(head+j+1+i)&MASK;buf[s]=mrem[i];pos[mrem[i]]=s;}
    pos[u]=-1;plen=moldplen;
}

static void sa(long long iters,double T0,double T1){
    double logT0=log(T0),logT1=log(T1);
    for(long long it=0;it<iters;it++){
        double frac=(double)it/(double)iters;
        double T=exp(logT0+(logT1-logT0)*frac);
        int oldlen=plen;
        int t=rndi(2);
        if(t==0)do_front();else do_back();
        int newlen=plen;
        if(newlen>oldlen || (newlen<oldlen && rndd()<exp((double)(newlen-oldlen)/T))){
            record();
        } else { if(t==0)undo_front();else undo_back(); }
    }
}

/* Warnsdorff-style randomized greedy construction from one start vertex */
static int construct(int startv){
    set_path(&startv,1);
    for(;;){
        int bestc=99,bc=0,cand[12],cf[12];
        for(int side=0;side<2;side++){
            int e = side?V(plen-1):V(0);
            for(int k=0;k<6;k++){
                int u=adj[e][k];
                if(pos[u]>=0) continue;
                int ok=1;
                for(int t=0;t<6;t++){int w=adj[u][t]; if(w!=e && pos[w]>=0){ok=0;break;}}
                if(!ok) continue;
                /* score: count free neighbors of u after adding (approx) */
                int sc=0;
                for(int t=0;t<6;t++){int w=adj[u][t]; if(pos[w]<0 && w!=u) sc++;}
                if(sc<bestc){bestc=sc;bc=0;cand[bc]=u;cf[bc]=side;bc++;}
                else if(sc==bestc && bc<12){cand[bc]=u;cf[bc]=side;bc++;}
            }
        }
        if(bc==0) break;
        int pick=rndi(bc);
        int u=cand[pick];
        if(cf[pick]==0){head=(head-1)&MASK;buf[head]=u;pos[u]=head;plen++;}
        else{int s=(head+plen)&MASK;buf[s]=u;pos[u]=s;plen++;}
    }
    return plen;
}

int main(int argc,char**argv){
    long long seed = argc>1?atoll(argv[1]):12345;
    rs=88172645463325252ULL ^ (unsigned long long)seed;
    int mode = argc>2?atoi(argv[2]):0;
    long long iters = argc>3?atoll(argv[3]):2000000LL;
    double T0 = argc>4?atof(argv[4]):6.0;
    double T1 = argc>5?atof(argv[5]):0.3;
    if(argc>6) outfile=argv[6];
    build();
    if(mode==0){
        init_path(); greedy_fill_full();
        record();
        sa(iters,T0,T1);
        set_path(bestbuf,bestlen); greedy_fill_full(); record();
    } else if(mode==1){
        /* iterated local search */
        init_path(); greedy_fill_full(); record();
        long long fails=0;
        for(long long it=0;it<iters;it++){
            int curlen=plen; int saved[BUFSZ]; for(int i=0;i<plen;i++)saved[i]=V(i);
            int k=1+rndi(3);
            for(int z=0;z<k;z++){ if(rndi(2))do_front();else do_back(); }
            greedy_fill_full();
            if(plen>=curlen){ record(); }
            else { set_path(saved,curlen); }
        }
    } else if(mode==2){
        for(long long it=0;it<iters;it++){
            int s=rndi(N);
            construct(s);
            record();
        }
    } else if(mode==3){
        /* hybrid: multi-start construct, then SA polish on best */
        for(long long it=0;it<iters;it++){ int s=rndi(N); construct(s); record(); }
        set_path(bestbuf,bestlen); greedy_fill_full(); record();
        sa(iters*20,T0,T1);
        set_path(bestbuf,bestlen); greedy_fill_full(); record();
    }
    fprintf(stderr,"best %d\n",bestlen);
    return 0;
}
