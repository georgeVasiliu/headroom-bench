#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#ifndef N
#define N 20
#endif

static int L[N][N];
static int cnt[N][N];
static long long total;
static unsigned long long rng;
static inline unsigned long long xr(void){ rng^=rng<<13; rng^=rng>>7; rng^=rng<<17; return rng; }
static inline int rnd(int n){ return (int)(xr()%(unsigned long long)n); }
static inline double drnd(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }

static int paircount(const int *a, const int *b){
  int inv[N], perm[N], c2=0, s, c;
  for(c=0;c<N;c++) inv[a[c]]=c;
  for(s=0;s<N;s++) perm[s]=b[inv[s]];
  for(s=0;s<N;s++) if(perm[s]>s && perm[perm[s]]==s) c2++;
  return c2;
}
static void fullrecount(void){ int i,j; total=0;
  for(i=0;i<N;i++) for(j=i+1;j<N;j++){cnt[i][j]=paircount(L[i],L[j]); total+=cnt[i][j];} }

static void write_solution(const char *path,int M[N][N]){
  FILE *f=fopen(path,"w"); int i,j;
  for(i=0;i<N;i++){ for(j=0;j<N;j++){ if(j) fputc(' ',f); fprintf(f,"%d",M[i][j]); } fputc('\n',f); }
  fclose(f);
}

/* ---------- seeds ---------- */
static void seed_cyclic(void){ int i,j; for(i=0;i<N;i++) for(j=0;j<N;j++) L[i][j]=(i+j)%N; }
static void seed_dihedral(void){
  int m=N/2;
  int el[N][2], idx[2][16], k=0,a,i,j;
  for(a=0;a<2;a++) for(i=0;i<m;i++){ el[k][0]=a; el[k][1]=i; idx[a][i]=k; k++; }
  for(i=0;i<N;i++) for(j=0;j<N;j++){
    int a1=el[i][0],i1=el[i][1],b=el[j][0],j1=el[j][1];
    int aa=a1^b; int ii=((i1 + ((a1==0)?j1:-j1))%m+m)%m;
    L[i][j]=idx[aa][ii];
  }
}

static int bestL[N][N];
static long long besttotal;
static void save_best(const char *path){
  int i,j; for(i=0;i<N;i++) for(j=0;j<N;j++) bestL[i][j]=L[i][j];
  besttotal=total; write_solution(path,L);
}

/* 2-row trade */
static int move2(int i,int j,int include2,int *cols){
  int inv[N], perm[N], s,c;
  for(c=0;c<N;c++) inv[L[i][c]]=c;
  for(s=0;s<N;s++) perm[s]=L[j][inv[s]];
  int seen[N]; memset(seen,0,sizeof(seen));
  int cycOf[N], cycLen[N], ncyc=0;
  for(s=0;s<N;s++) if(!seen[s]){ int len=0,t=s;
    do{ seen[t]=1; cycOf[t]=ncyc; len++; t=perm[t]; } while(t!=s);
    cycLen[ncyc]=len; ncyc++; }
  int chosen[N]; memset(chosen,0,sizeof(chosen)); int any=0,k;
  for(k=0;k<ncyc;k++){ int len=cycLen[k];
    if(len==1) continue; if(len==2 && !include2) continue;
    if(rnd(2)){ chosen[k]=1; any=1; } }
  if(!any){ int elig[N],ne=0;
    for(k=0;k<ncyc;k++) if(cycLen[k]>=3 || (include2&&cycLen[k]==2)) elig[ne++]=k;
    if(ne==0) return 0; chosen[elig[rnd(ne)]]=1; }
  int ncols=0;
  for(s=0;s<N;s++) if(chosen[cycOf[s]]) cols[ncols++]=inv[s];
  for(k=0;k<ncols;k++){ c=cols[k]; int tmp=L[i][c]; L[i][c]=L[j][c]; L[j][c]=tmp; }
  return ncols;
}

/* 3-row trade: rows i,j,k share symbol sets on chosen union of blocks */
static int par[N];
static int find(int x){ while(par[x]!=x){ par[x]=par[par[x]]; x=par[x]; } return x; }
static void uni(int a,int b){ a=find(a); b=find(b); if(a!=b) par[a]=b; }

static int move3(int i,int j,int k,int *cols){
  int invi[N], invk[N], s,c;
  int permij[N], permik[N];
  for(c=0;c<N;c++){ invi[L[i][c]]=c; }
  for(c=0;c<N;c++){ invk[L[k][c]]=c; }
  for(s=0;s<N;s++){ permij[s]=L[j][invi[s]]; permik[s]=L[k][invi[s]]; }
  for(s=0;s<N;s++) par[s]=s;
  /* union cycles of permij and permik */
  int seen[N];
  memset(seen,0,sizeof(seen));
  for(s=0;s<N;s++) if(!seen[s]){ int t=s; do{ seen[t]=1; uni(t,permij[t]); t=permij[t]; } while(t!=s); }
  memset(seen,0,sizeof(seen));
  for(s=0;s<N;s++) if(!seen[s]){ int t=s; do{ seen[t]=1; uni(t,permik[t]); t=permik[t]; } while(t!=s); }
  int blkOf[N]; int nb=0; int blk[N];
  for(s=0;s<N;s++) blk[s]=-1;
  for(s=0;s<N;s++){ int r=find(s); if(blk[r]<0) blk[r]=nb++; blkOf[s]=blk[r]; }
  if(nb<2) return 0; /* whole set only -> row permutation, useless */
  int chosen[N]; memset(chosen,0,sizeof(chosen)); int any=0;
  for(int b=0;b<nb;b++) if(rnd(2)){ chosen[b]=1; any=1; }
  if(!any) chosen[rnd(nb)]=1;
  int ncols=0;
  for(s=0;s<N;s++) if(chosen[blkOf[s]]) cols[ncols++]=invi[s];
  if(ncols==0||ncols==N) return 0;
  for(int q=0;q<ncols;q++){ c=cols[q]; int a=L[i][c],b=L[j][c],d=L[k][c];
    L[i][c]=b; L[j][c]=d; L[k][c]=a; }
  return ncols;
}

static void touch3(int i,int j,int k){
  int t[3]={i,j,k};
  for(int a=0;a<3;a++) for(int b=a+1;b<3;b++){ int x=t[a],y=t[b]; if(x>y){int q=x;x=y;y=q;} cnt[x][y]=paircount(L[x],L[y]); }
  for(int q=0;q<3;q++){ int r=t[q];
    for(int o=0;o<N;o++){ if(o==i||o==j||o==k) continue; int x=r,y=o; if(x>y){int z=x;x=y;y=z;} cnt[x][y]=paircount(L[x],L[y]); } }
}
static void touch2(int i,int j){
  for(int o=0;o<N;o++){ if(o==i||o==j) continue;
    int x=i,y=o; if(x>y){int z=x;x=y;y=z;} cnt[x][y]=paircount(L[x],L[y]);
    x=j;y=o; if(x>y){int z=x;x=y;y=z;} cnt[x][y]=paircount(L[x],L[y]); }
  int x=i,y=j; if(x>y){int z=x;x=y;y=z;} cnt[x][y]=paircount(L[x],L[y]);
}
static long long sumall(void){ long long s=0; for(int i=0;i<N;i++) for(int j=i+1;j<N;j++) s+=cnt[i][j]; return s; }

int main(int argc,char**argv){
  const char *out=(argc>1)?argv[1]:"/work/best.txt";
  double tlimit=(argc>2)?atof(argv[2]):10.0;
  int seedmode=(argc>3)?atoi(argv[3]):0;
  unsigned long long sd=(argc>4)?strtoull(argv[4],0,10):1ULL;
  rng=sd*6364136223846793005ULL+1442695040888963407ULL; if(!rng)rng=1;
  for(int q=0;q<20;q++) xr();
  clock_t t0=clock();
  if(seedmode==0) seed_dihedral(); else if(seedmode==1) seed_cyclic(); else seed_dihedral();
  fullrecount(); save_best(out);
  fprintf(stderr,"n=%d seed=%d start=%lld\n",N,seedmode,total);
  int cols[N]; long long iters=0; int stag=0; double lastimp=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tlimit) break;
    double frac=el/tlimit;
    double temp=2.5*pow(0.01/2.5,frac);
    long long before=total;
    int type=(rnd(3)==0)?3:2;
    int n=0, ii=0,jj=0,kk=0;
    if(type==2){
      ii=rnd(N); jj=rnd(N); if(ii==jj) continue;
      n=move2(ii,jj,rnd(4)==0,cols);
      if(!n) continue;
      touch2(ii,jj);
    } else {
      ii=rnd(N); jj=rnd(N); kk=rnd(N);
      if(ii==jj||ii==kk||jj==kk) continue;
      n=move3(ii,jj,kk,cols);
      if(!n) continue;
      touch3(ii,jj,kk);
    }
    iters++;
    long long now=sumall();
    long long delta=now-before;
    int accept=(delta>=0)||(drnd()<exp((double)delta/temp));
    if(accept){
      total=now;
      if(total>besttotal){ save_best(out); stag=0; lastimp=el;
        fprintf(stderr,"iter %lld total=%lld t=%.1f\n",iters,total,el); }
      else stag++;
    } else {
      /* undo */
      if(type==2){ for(int q=0;q<n;q++){ int c=cols[q]; int tmp=L[ii][c]; L[ii][c]=L[jj][c]; L[jj][c]=tmp; }
        touch2(ii,jj); }
      else { for(int q=0;q<n;q++){ int c=cols[q]; int a=L[ii][c],b=L[jj][c],d=L[kk][c]; L[ii][c]=d; L[jj][c]=a; L[kk][c]=b; }
        touch3(ii,jj,kk); }
      total=before; stag++;
    }
    if(stag>200000){
      /* restart: copy best then perturb with accepted-random trades */
      for(int a=0;a<N;a++) for(int b=0;b<N;b++) L[a][b]=bestL[a][b];
      fullrecount();
      int pert=5+rnd(25);
      for(int q=0;q<pert;q++){
        int a=rnd(N),b=rnd(N); if(a==b) continue;
        int nn=move2(a,b,1,cols); if(nn) touch2(a,b);
      }
      total=sumall(); stag=0;
    }
  }
  fprintf(stderr,"done iters=%lld best=%lld\n",iters,besttotal);
  write_solution(out,bestL);
  return 0;
}
