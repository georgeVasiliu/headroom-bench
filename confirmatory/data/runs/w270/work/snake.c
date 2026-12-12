#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

static int adj[N][6];
static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int n){ return (int)(rnd()%(unsigned long long)n); }
static inline double rndd(){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static int pth[2*N]; static int L,R;
static unsigned char inS[N]; static int cnt[N];
static int bestp[N]; static int bestm=0;
static int savep[N]; static int savem=0;
static unsigned char saveInS[N]; static int saveCnt[N]; static int saveL,saveR;
static int curp[N]; static int curm=0; static unsigned char curInS[N]; static int curCnt[N]; static int curL,curR;

static inline int len(){ return R-L+1; }
static inline void addfront(int w){ pth[--L]=w; inS[w]=1; for(int i=0;i<6;i++)cnt[adj[w][i]]++; }
static inline void addback(int w){ pth[++R]=w; inS[w]=1; for(int i=0;i<6;i++)cnt[adj[w][i]]++; }
static inline void popfront(){ int w=pth[L++]; inS[w]=0; for(int i=0;i<6;i++)cnt[adj[w][i]]--; }
static inline void popback(){ int w=pth[R--]; inS[w]=0; for(int i=0;i<6;i++)cnt[adj[w][i]]--; }

static double greedprob=0.85;

static void grow(void){
  for(;;){
    int cand[12]; int sc[12]; int nc=0;
    int ends[2]; int nends = (L==R)?1:2; ends[0]=pth[L]; ends[1]=pth[R];
    for(int ei=0;ei<nends;ei++){
      int e=ends[ei];
      for(int i=0;i<6;i++){
        int w=adj[e][i];
        if(inS[w]||cnt[w]!=1) continue;
        int s=0;
        for(int j=0;j<6;j++){ int u=adj[w][j]; if(!inS[u]&&cnt[u]==0) s++; }
        cand[nc]=w; sc[nc]=s; nc++;
      }
    }
    if(nc==0) return;
    int pick=0;
    if(rndd()<greedprob){ for(int i=1;i<nc;i++) if(sc[i]>sc[pick]) pick=i; }
    else pick=rndint(nc);
    int w=cand[pick];
    int atfront=0;
    if(nends==1) atfront=1;
    else { for(int i=0;i<6;i++) if(adj[w][i]==pth[L]) atfront=1; }
    if(atfront) addfront(w); else addback(w);
  }
}

static void store_best(void){
  if(len()>bestm){ bestm=len(); memcpy(bestp,pth+L,bestm*sizeof(int)); }
}

static void save_state(void){
  savem=len(); memcpy(savep,pth+L,savem*sizeof(int)); memcpy(saveInS,inS,N); memcpy(saveCnt,cnt,N*sizeof(int)); saveL=L; saveR=R;
}
static void load_state(void){
  memcpy(pth+N-savem,savep,savem*sizeof(int)); L=N-savem; R=N-1;
  memcpy(inS,saveInS,N); memcpy(cnt,saveCnt,N*sizeof(int));
}
static void save_cur(void){
  curm=len(); memcpy(curp,pth+L,curm*sizeof(int)); memcpy(curInS,inS,N); memcpy(curCnt,cnt,N*sizeof(int));
}
static void load_cur(void){
  memcpy(pth+N-curm,curp,curm*sizeof(int)); L=N-curm; R=N-1;
  memcpy(inS,curInS,N); memcpy(cnt,curCnt,N*sizeof(int));
}

static void restart(void){
  memset(inS,0,N); memset(cnt,0,N*sizeof(int)); L=N; R=N-1;
  int v=rndint(N);
  addfront(v);
  grow();
  store_best();
  save_cur();
}

int main(int argc,char**argv){
  double tlimit = argc>1? atof(argv[1]) : 10.0;
  if(argc>2) rs = (unsigned long long)atoll(argv[2])*2654435761ULL+88172645463325252ULL;
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z),k=0;
    adj[v][k++]=vid((x+1)%NX,y,z);
    adj[v][k++]=vid((x+NX-1)%NX,y,z);
    adj[v][k++]=vid(x,(y+1)%NY,z);
    adj[v][k++]=vid(x,(y+NY-1)%NY,z);
    adj[v][k++]=vid(x,y,(z+1)%NZ);
    adj[v][k++]=vid(x,y,(z+NZ-1)%NZ);
  }
  restart();
  long long it=0, lastimp=0;
  clock_t t0=clock();
  for(;;){
    it++;
    if((it&1023)==0){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>tlimit) break;
    }
    save_state();
    int m=len();
    int maxk = m-1; if(maxk>40) maxk=40; if(maxk<1) maxk=1;
    int k=1+rndint(maxk);
    int side=rndint(2);
    for(int i=0;i<k;i++){ if(len()<=1) break; if(side==0) popfront(); else popback(); }
    grow();
    int nl=len();
    if(nl>bestm){ bestm=nl; memcpy(bestp,pth+L,bestm*sizeof(int)); lastimp=it;
      FILE*f=fopen("best.txt","w"); for(int i=0;i<bestm;i++){int v=bestp[i];fprintf(f,"%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ);} fclose(f);
    }
    if(nl>=m){ save_cur(); }
    else { load_state(); }
    if(it-lastimp>20000){ restart(); lastimp=it; }
  }
  printf("best %d  iters %lld\n",bestm,it);
  FILE*f=fopen("best.txt","w"); for(int i=0;i<bestm;i++){int v=bestp[i];fprintf(f,"%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ);} fclose(f);
  return 0;
}
