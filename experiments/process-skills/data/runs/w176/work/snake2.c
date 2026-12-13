#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifndef NX
#define NX 7
#endif
#ifndef NY
#define NY 8
#endif
#ifndef NZ
#define NZ 9
#endif
#define N (NX*NY*NZ)

static int nb[N][6];
static int pos_[N], path_[N], cnt[N], m, nz;
static int bestpath[N], bestm;
static unsigned long long rs;
static int g_dim[3]={NX,NY,NZ};

static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>11); }
static inline int idx(int x,int y,int z){ return (x*NY+y)*NZ+z; }

static void build(void){
  int x,y,z,k;
  for(x=0;x<NX;x++) for(y=0;y<NY;y++) for(z=0;z<NZ;z++){
    int v=idx(x,y,z); k=0;
    nb[v][k++]=idx((x+1)%NX,y,z);
    nb[v][k++]=idx((x+NX-1)%NX,y,z);
    nb[v][k++]=idx(x,(y+1)%NY,z);
    nb[v][k++]=idx(x,(y+NY-1)%NY,z);
    nb[v][k++]=idx(x,y,(z+1)%NZ);
    nb[v][k++]=idx(x,y,(z+NZ-1)%NZ);
  }
}
static void reset(void){ int i; for(i=0;i<N;i++){pos_[i]=-1;cnt[i]=0;} m=0; nz=N; }
static inline void add(int v){
  int i;
  pos_[v]=m; path_[m++]=v;
  if(cnt[v]==0) nz--;
  for(i=0;i<6;i++){ int w=nb[v][i]; cnt[w]++; if(pos_[w]<0 && cnt[w]==1) nz--; }
}
static inline void rem(void){
  int i, v=path_[--m];
  pos_[v]=-1;
  for(i=0;i<6;i++){ int w=nb[v][i]; if(pos_[w]<0 && cnt[w]==1) nz++; cnt[w]--; }
  if(cnt[v]==0) nz++;
}
static void savebest(void){ if(m>bestm){ bestm=m; memcpy(bestpath,path_,sizeof(int)*m); } }

/* candidate list for endpoint */
static int cand_buf[8], cand_sc[8];
static inline int getcand(void){
  int e=path_[m-1], nc=0,i,j;
  for(i=0;i<6;i++){ int u=nb[e][i]; if(pos_[u]<0&&cnt[u]==1){
      int f=0; for(j=0;j<6;j++) if(pos_[nb[u][j]]<0) f++;
      cand_buf[nc]=u; cand_sc[nc]=f; nc++; } }
  return nc;
}
/* greedy extend (Warnsdorff) recording nothing; returns final m */
static int undo_stack[N];
static int greedy_extend(int rndv){
  int start=m;
  while(m<N){
    int nc=getcand(), bi=0, i;
    if(!nc) break;
    if(rndv){ /* random among top-2 */
      bi=0; for(i=1;i<nc;i++) if(cand_sc[i]<cand_sc[bi]) bi=i;
      if(rndv>1 && nc>1){ int bi2=-1; for(i=0;i<nc;i++) if(i!=bi && (bi2<0||cand_sc[i]<cand_sc[bi2])) bi2=i;
        if(bi2>=0 && (rnd()&1)) bi=bi2; }
    } else {
      bi=0; for(i=1;i<nc;i++) if(cand_sc[i]<cand_sc[bi]) bi=i;
    }
    add(cand_buf[bi]);
  }
  return m-start;
}
static void undo_to(int start){ while(m>start) rem(); }

static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec + 1e-9*ts.tv_nsec; }

static void printpath(int *p,int n){
  int i; for(i=0;i<n;i++){ int v=p[i]; int x=v/(NY*NZ); int r=v%(NY*NZ); int y=r/NZ; int z=r%NZ; printf("%d %d %d\n",x,y,z);} }

int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):10.0;
  rs = argc>2?strtoull(argv[2],0,10):12345;
  int mode = argc>3?atoi(argv[3]):1;
  const char *outf = argc>4?argv[4]:"best.txt";
  build(); bestm=0;
  double t0=now();
  long long trials=0;
  while(now()-t0<tlimit){
    reset();
    int s=(int)(rnd()%N);
    add(s);
    if(mode==0){ greedy_extend(0); savebest(); }
    else if(mode==1){ greedy_extend(1); savebest(); }
    else if(mode==5){
      int curpath[N], curlen=0, i, L;
      /* initial rollout build */
      while(m<N){
        int nc=getcand(),bi=-1,bv=-1; int loc[8]; int j;
        if(!nc) break;
        for(j=0;j<nc;j++) loc[j]=cand_buf[j];
        for(j=0;j<nc;j++){ int st=m; add(loc[j]); greedy_extend(0); int val=m; undo_to(st); if(val>bv){bv=val;bi=j;} }
        add(loc[bi]);
      }
      savebest(); memcpy(curpath,bestpath,sizeof(int)*bestm); curlen=bestm;
      while(now()-t0<tlimit){
        reset();
        for(i=0;i<curlen;i++) add(curpath[i]);
        L = curlen - (int)(1+rnd()%70); if(L<20) L=20;
        while(m>L) rem();
        while(m<N){
          int nc=getcand(),bi=-1,bv=-1,j; int loc[8];
          if(!nc) break;
          for(j=0;j<nc;j++) loc[j]=cand_buf[j];
          for(j=0;j<nc;j++){ int st=m,val=-1,k;
            for(k=0;k<3;k++){ st=m; add(loc[j]); greedy_extend(1); if(m>val) val=m; undo_to(st); }
            if(val>bv){bv=val;bi=j;} }
          add(loc[bi]);
        }
        if(m>=curlen-4){ memcpy(curpath,path_,sizeof(int)*m); curlen=m; }
        savebest();
      }
      break;
    }
    else if(mode==4){
      /* initial rollout build */
      while(m<N){
        int nc=getcand(),i,bi=-1,bv=-1; int loc[8];
        if(!nc) break;
        for(i=0;i<nc;i++) loc[i]=cand_buf[i];
        for(i=0;i<nc;i++){ int st=m; add(loc[i]); greedy_extend(0); int val=m; undo_to(st); if(val>bv){bv=val;bi=i;} }
        add(loc[bi]);
      }
      savebest();
      while(now()-t0<tlimit){
        reset();
        int i,L;
        for(i=0;i<bestm;i++) add(bestpath[i]);
        L = bestm - (int)(1+rnd()%45); if(L<20) L=20;
        while(m>L) rem();
        while(m<N){
          int nc=getcand(),bi=-1,bv=-1,best2=-1; int loc[8];
          if(!nc) break;
          for(i=0;i<nc;i++) loc[i]=cand_buf[i];
          for(i=0;i<nc;i++){ int st=m; add(loc[i]); greedy_extend(1); int v1=m; undo_to(st);
                             st=m; add(loc[i]); greedy_extend(1); int v2=m; undo_to(st);
                             int val=v1>v2?v1:v2; if(val>bv){bv=val;bi=i;} }
          add(loc[bi]);
        }
        savebest();
        trials++;
      }
      break;
    }
    else { /* rollout lookahead */
      while(m<N){
        int nc=getcand(), i, bi=-1, bv=-1;
        int loc[8];
        if(!nc) break;
        for(i=0;i<nc;i++) loc[i]=cand_buf[i];
        for(i=0;i<nc;i++){
          int st=m;
          add(loc[i]);
          greedy_extend(mode==3?1:0);
          int val=m;
          undo_to(st);
          if(val>bv){ bv=val; bi=i; }
        }
        add(loc[bi]);
      }
      savebest();
    }
    trials++;
    if((trials%1000)==0) fprintf(stderr,"t=%.1f trials=%lld best=%d\n",now()-t0,trials,bestm);
  }
  fprintf(stderr,"best=%d\n",bestm);
  printpath(bestpath,bestm);
  if(outf) { FILE*f=fopen(outf,"w"); if(f){ int i; for(i=0;i<bestm;i++){int v=bestpath[i];int x=v/(NY*NZ);int r=v%(NY*NZ);int y=r/NZ;int z=r%NZ;fprintf(f,"%d %d %d\n",x,y,z);} fclose(f);} }
  return 0;
}
