#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static int DIM[3], ND, N, DEG;
static int *nb;
static int *posA,*pathA,*inpath,*adjcnt;
static int m;

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned long long)n); }
static inline double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static int bestLen=0, *bestPathA; static int *removedBuf;

static inline void add_vertex(int v){
  pathA[m]=v; posA[v]=m; m++; inpath[v]=1;
  int i; for(i=0;i<DEG;i++) adjcnt[nb[v*DEG+i]]++;
}
static inline void pop_vertex(void){
  int v=pathA[--m];
  inpath[v]=0; posA[v]=-1;
  int i; for(i=0;i<DEG;i++) adjcnt[nb[v*DEG+i]]--;
}
static void reverse_path(void){
  int i;
  for(i=0;i<m;i++) posA[pathA[i]]=m-1-i;
  for(i=0;i<m/2;i++){ int t=pathA[i]; pathA[i]=pathA[m-1-i]; pathA[m-1-i]=t; }
}
static int try_extend(int warn){
  int added=0;
  for(;;){
    int e=pathA[m-1];
    int cand[8],nc=0,i;
    for(i=0;i<DEG;i++){ int v=nb[e*DEG+i]; if(!inpath[v] && adjcnt[v]==1) cand[nc++]=v; }
    if(!nc) break;
    int pick;
    if(!warn||nc==1) pick=cand[rndi(nc)];
    else{
      int bestc=cand[0],bestsc=99,j;
      for(j=0;j<nc;j++){
        int v=cand[j],sc=0;
        for(i=0;i<DEG;i++){ int u=nb[v*DEG+i]; if(!inpath[u]&&adjcnt[u]==1) sc++; }
        if(sc<bestsc||(sc==bestsc&&(rnd()&1))){bestsc=sc;bestc=v;}
      }
      pick=bestc;
    }
    add_vertex(pick); added++;
  }
  return added;
}

static int extBest, extNodes, nodeBudget;
static int *curStack, *extBestStack; static int dc;
static void dfs(void){
  if(dc>extBest){ extBest=dc; memcpy(extBestStack,curStack,dc*sizeof(int)); }
  if(++extNodes>nodeBudget) return;
  int e=pathA[m-1];
  int cand[8],nc=0,i,j;
  for(i=0;i<DEG;i++){ int v=nb[e*DEG+i]; if(!inpath[v]&&adjcnt[v]==1) cand[nc++]=v; }
  if(!nc) return;
  /* order: warnsdorff score with jitter */
  int sc[8];
  for(j=0;j<nc;j++){ int v=cand[j],s=0; for(i=0;i<DEG;i++){int u=nb[v*DEG+i]; if(!inpath[u]&&adjcnt[u]==1)s++;} sc[j]=s*2 + rndi(3); }
  for(i=1;i<nc;i++){ int ks=sc[i],kc=cand[i],k=i; while(k>0&&sc[k-1]>ks){sc[k]=sc[k-1];cand[k]=cand[k-1];k--;} sc[k]=ks;cand[k]=kc; }
  for(i=0;i<nc;i++){
    add_vertex(cand[i]); curStack[dc++]=cand[i];
    dfs();
    dc--; pop_vertex();
    if(extNodes>nodeBudget) break;
  }
}

static void save_best(void){ if(m>bestLen){ bestLen=m; memcpy(bestPathA,pathA,m*sizeof(int)); } }

static void greedy_init(void){
  while(m>0) pop_vertex();
  add_vertex(rndi(N));
  try_extend(rnd()&1);
  reverse_path(); try_extend(rnd()&1);
  if(rnd()&1) reverse_path();
}

int main(int argc,char**argv){
  DIM[0]=atoi(argv[1]); DIM[1]=atoi(argv[2]);
  if(argc>7 && atoi(argv[3])>1){ DIM[2]=atoi(argv[3]); ND=3; } else { DIM[2]=1; ND=2; }
  long long iters=atoll(argv[4]);
  unsigned long long seed=strtoull(argv[5],0,10);
  nodeBudget=atoi(argv[6]);
  int Lmax=atoi(argv[7]);
  double T=atof(argv[8]);
  const char*out=argv[9];
  N=DIM[0]*DIM[1]*DIM[2]; DEG=2*ND;
  nb=malloc(sizeof(int)*N*DEG);
  posA=malloc(sizeof(int)*N); pathA=malloc(sizeof(int)*N); inpath=malloc(sizeof(int)*N);
  adjcnt=malloc(sizeof(int)*N); curStack=malloc(sizeof(int)*N); extBestStack=malloc(sizeof(int)*N);
  bestPathA=malloc(sizeof(int)*N); removedBuf=malloc(sizeof(int)*N);
  int x,y,z,i;
  for(x=0;x<DIM[0];x++)for(y=0;y<DIM[1];y++)for(z=0;z<DIM[2];z++){
    int v=(x*DIM[1]+y)*DIM[2]+z; int k=0;
    int c[3]; c[0]=x;c[1]=y;c[2]=z;
    int d;
    for(d=0;d<ND;d++){
      int t[3]; t[0]=c[0];t[1]=c[1];t[2]=c[2];
      t[d]=(c[d]+1)%DIM[d]; nb[v*DEG+k++]=(t[0]*DIM[1]+t[1])*DIM[2]+t[2];
      t[d]=(c[d]+DIM[d]-1)%DIM[d]; nb[v*DEG+k++]=(t[0]*DIM[1]+t[1])*DIM[2]+t[2];
    }
  }
  rs=seed*2654435761ULL+1234567ULL; if(!rs) rs=1;
  for(i=0;i<N;i++){posA[i]=-1;inpath[i]=0;adjcnt[i]=0;}
  m=0; greedy_init(); save_best();
  long long it;
  for(it=0;it<iters;it++){
    if((rnd()&1)) reverse_path();
    int L;
    unsigned r=rnd()%100;
    if(r<55) L=1+rndi(Lmax);
    else if(r<90) L=1+rndi(m>2?m-1:1);
    else L=1+rndi(Lmax>2?Lmax/2+1:1);
    if(L>=m) continue;
    int *removed=removedBuf;
    int oldm=m;
    for(i=0;i<L;i++){ removed[i]=pathA[m-1]; pop_vertex(); }
    extBest=0; extNodes=0; dc=0;
    dfs();
    for(i=0;i<extBest;i++) add_vertex(extBestStack[i]);
    save_best();
    int delta=m-oldm;
    int accept=(delta>=0)||(rndd()<exp((double)delta/T));
    if(!accept){
      for(i=0;i<extBest;i++) pop_vertex();
      for(i=L-1;i>=0;i--) add_vertex(removed[i]);
    }

    if((it&0x3FFFFF)==0x3FFFFF){
      fprintf(stderr,"it=%lld best=%d cur=%d\n",it+1,bestLen,m);
      FILE*f=fopen(out,"w");
      for(i=0;i<bestLen;i++){ int v=bestPathA[i]; int zz=v%DIM[2]; int t2=v/DIM[2]; int yy=t2%DIM[1]; int xx=t2/DIM[1];
        if(ND==3) fprintf(f,"%d %d %d\n",xx,yy,zz); else fprintf(f,"%d %d\n",xx,yy); }
      fclose(f);
    }
  }
  FILE*f=fopen(out,"w");
  for(i=0;i<bestLen;i++){ int v=bestPathA[i]; int zz=v%DIM[2]; int t2=v/DIM[2]; int yy=t2%DIM[1]; int xx=t2/DIM[1];
    if(ND==3) fprintf(f,"%d %d %d\n",xx,yy,zz); else fprintf(f,"%d %d\n",xx,yy); }
  fclose(f);
  printf("BEST %d\n",bestLen);
  return 0;
}
