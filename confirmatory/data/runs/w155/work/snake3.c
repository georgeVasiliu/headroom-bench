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
    for(int i=0;i<bestlen;i++){int x,y,z;dec(bestbuf[i],&x,&y,&z);fprintf(f,"%d %d %d\n",x,y,z);}
    fclose(f);
}
static void record(void){ if(plen>bestlen){bestlen=plen;for(int i=0;i<plen;i++)bestbuf[i]=V(i);savebest();} }

static void build(void){
    for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
        int i=idx(x,y,z),k=0;
        adj[i][k++]=idx((x+1)%NX,y,z); adj[i][k++]=idx((x+NX-1)%NX,y,z);
        adj[i][k++]=idx(x,(y+1)%NY,z); adj[i][k++]=idx(x,(y+NY-1)%NY,z);
        adj[i][k++]=idx(x,y,(z+1)%NZ); adj[i][k++]=idx(x,y,(z+NZ-1)%NZ);
    }
}
static void set_path(const int* a,int n){
    for(int i=0;i<N;i++)pos[i]=-1;
    head=256; plen=n;
    for(int i=0;i<n;i++){int s=(head+i)&MASK;buf[s]=a[i];pos[a[i]]=s;}
}
static void init_path(void){
    for(int i=0;i<N;i++)pos[i]=-1;
    head=256; plen=0;
    int s=rndi(N); buf[head]=s; pos[s]=head; plen=1;
}

/* valid extension of endpoint e? returns vertex or -1 */
static inline int ext_ok(int e,int u){
    if(pos[u]>=0) return 0;
    for(int t=0;t<6;t++){int w=adj[u][t]; if(w!=e && pos[w]>=0) return 0;}
    return 1;
}
static int nvalidext(int u){ /* number of valid extensions from vertex u (already in path) */
    int c=0;
    for(int k=0;k<6;k++){int w=adj[u][k]; if(pos[w]<0 && ext_ok(u,w)) c++;}
    return c;
}
static void push_front(int u){head=(head-1)&MASK;buf[head]=u;pos[u]=head;plen++;}
static void push_back(int u){int s=(head+plen)&MASK;buf[s]=u;pos[u]=s;plen++;}

static int try_extend(void){
    int front=rndi(2);
    int e=front?V(0):V(plen-1);
    int cand[6],nc=0;
    for(int k=0;k<6;k++){int u=adj[e][k]; if(ext_ok(e,u))cand[nc++]=u;}
    if(nc==0) return 0;
    int u=cand[rndi(nc)];
    if(front)push_front(u);else push_back(u);
    return 1;
}
/* insertion of free u between two consecutive path vertices */
static int insert_v(int u){
    int a=-1,b=-1,cnt=0;
    for(int k=0;k<6;k++){
        int w=adj[u][k];
        if(pos[w]>=0){ if(cnt==0)a=REL(w); else if(cnt==1)b=REL(w); cnt++; if(cnt>2)return 0; }
    }
    if(cnt!=2) return 0;
    if(a>b){int t=a;a=b;b=t;}
    if(b!=a+1) return 0;
    for(int i=plen-1;i>=b;i--){int s=(head+i+1)&MASK;int w=buf[(head+i)&MASK];buf[s]=w;pos[w]=s;}
    int s=(head+b)&MASK;buf[s]=u;pos[u]=s;plen++;
    return 1;
}
static int try_insert_any(void){
    int st=rndi(N);
    for(int t=0;t<N;t++){int u=(st+t)%N; if(pos[u]<0 && insert_v(u)) return 1;}
    return 0;
}
static void greedy_fill(void){ while(try_extend()); }
static void greedy_fill_full(void){ while(try_extend()||try_insert_any()); }

/* ---- backbite with undo ---- */
static int mu, mj, mnrem, moldplen;
static int mrem[BUFSZ];

static void do_front(void){
    mu=-1; mnrem=0; moldplen=plen;
    int e=V(0); int u=adj[e][rndi(6)];
    if(pos[u]>=0) return;
    mu=u; int j=-1;
    for(int t=0;t<6;t++){int w=adj[u][t]; if(pos[w]>=0){int r=REL(w); if(r>j)j=r;}}
    mj=j;
    if(j<0){push_front(u);}
    else{
        mnrem=j;
        for(int i=0;i<j;i++){int w=buf[(head+i)&MASK];mrem[i]=w;pos[w]=-1;}
        int s=(head+j-1)&MASK;buf[s]=u;pos[u]=s;head=s;plen=plen-j+1;
    }
}
static void undo_front(void){
    if(mu<0)return; int u=mu;
    if(mj<0){pos[u]=-1;head=(head+1)&MASK;plen--;return;}
    int j=mj;int nh=(head-(j-1))&MASK;
    for(int i=0;i<j;i++){int s=(nh+i)&MASK;buf[s]=mrem[i];pos[mrem[i]]=s;}
    pos[u]=-1;head=nh;plen=moldplen;
}
static void do_back(void){
    mu=-1; mnrem=0; moldplen=plen;
    int e=V(plen-1); int u=adj[e][rndi(6)];
    if(pos[u]>=0) return;
    mu=u; int j=plen;
    for(int t=0;t<6;t++){int w=adj[u][t]; if(pos[w]>=0){int r=REL(w); if(r<j)j=r;}}
    mj=j;
    if(j>=plen){push_back(u);}
    else{
        int nrem=plen-j-1; mnrem=nrem;
        for(int i=0;i<nrem;i++){int w=buf[(head+j+1+i)&MASK];mrem[i]=w;pos[w]=-1;}
        int s=(head+j+1)&MASK;buf[s]=u;pos[u]=s;plen=j+2;
    }
}
static void undo_back(void){
    if(mu<0)return; int u=mu;
    if(mj>=moldplen){pos[u]=-1;plen--;return;}
    int j=mj,nrem=mnrem;
    for(int i=0;i<nrem;i++){int s=(head+j+1+i)&MASK;buf[s]=mrem[i];pos[mrem[i]]=s;}
    pos[u]=-1;plen=moldplen;
}

static void sa(long long iters,double T0,double T1){
    double l0=log(T0),l1=log(T1);
    for(long long it=0;it<iters;it++){
        double T=exp(l0+(l1-l0)*(double)it/(double)iters);
        int oldlen=plen;int t=rndi(2);
        if(t==0)do_front();else do_back();
        if(plen>oldlen||(plen<oldlen&&rndd()<exp((double)(plen-oldlen)/T))) record();
        else {if(t==0)undo_front();else undo_back();}
    }
}

/* greedy construction with heuristic variant h */
static int construct(int startv,int h){
    set_path(&startv,1);
    for(;;){
        int bestsc=1<<20,bc=0,cand[16],cf[16];
        for(int side=0;side<2;side++){
            int e=side?V(plen-1):V(0);
            for(int k=0;k<6;k++){
                int u=adj[e][k];
                if(!ext_ok(e,u)) continue;
                int sc;
                if(h==0){sc=0;for(int t=0;t<6;t++)if(pos[adj[u][t]]<0)sc++;}
                else if(h==1){ /* valid extensions of u after adding (approx: treat u as in path) */
                    pos[u]=0; /* temporarily mark */
                    sc=nvalidext(u);
                    pos[u]=-1;
                } else if(h==2){sc=rndi(1000);}
                else {sc=0;for(int t=0;t<6;t++)if(pos[adj[u][t]]<0)sc++; sc=sc*10+side;}
                if(sc<bestsc){bestsc=sc;bc=0;cand[bc]=u;cf[bc]=side;bc++;}
                else if(sc==bestsc&&bc<16){cand[bc]=u;cf[bc]=side;bc++;}
            }
        }
        if(bc==0) break;
        int p=rndi(bc);int u=cand[p];
        if(cf[p]==0)push_front(u);else push_back(u);
    }
    return plen;
}

int main(int argc,char**argv){
    long long seed=argc>1?atoll(argv[1]):12345;
    rs=88172645463325252ULL^(unsigned long long)seed;
    int mode=argc>2?atoi(argv[2]):0;
    long long iters=argc>3?atoll(argv[3]):2000000LL;
    double T0=argc>4?atof(argv[4]):6.0;
    double T1=argc>5?atof(argv[5]):0.3;
    if(argc>6)outfile=argv[6];
    int h=argc>7?atoi(argv[7]):0;
    build();
    if(mode==2){
        for(long long it=0;it<iters;it++){construct(rndi(N),h);record();}
    } else if(mode==3){
        for(long long it=0;it<iters;it++){construct(rndi(N),h);record();}
        set_path(bestbuf,bestlen);greedy_fill_full();record();
        sa(iters*10,T0,T1);
        set_path(bestbuf,bestlen);greedy_fill_full();record();
    } else if(mode==4){
        /* LNS / ILS with targeted repair */
        init_path();greedy_fill_full();record();
        int curlen=plen; static int saved[BUFSZ];
        for(long long it=0;it<iters;it++){
            curlen=plen; for(int i=0;i<plen;i++)saved[i]=V(i);
            int k=1+rndi(3);
            int freed[64],nf=0;
            for(int z=0;z<k;z++){
                if(rndi(2))do_front();else do_back();
                if(mu>=0)for(int i=0;i<mnrem;i++)freed[nf++]=mrem[i];
            }
            /* repair */
            int changed=1;
            while(changed){
                changed=0;
                for(int i=0;i<nf;i++){int u=freed[i]; if(pos[u]<0&&insert_v(u)){changed=1;}}
                if(try_extend()) changed=1;
            }
            if(plen>=curlen) record();
            else set_path(saved,curlen);
        }
    } else if(mode==0){
        init_path();greedy_fill_full();record();
        sa(iters,T0,T1);
        set_path(bestbuf,bestlen);greedy_fill_full();record();
    }
    fprintf(stderr,"best %d\n",bestlen);
    return 0;
}
