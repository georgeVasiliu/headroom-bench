#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 20
static int L[N][N];
static int cnt[N][N];
static long long total;
static unsigned long long rng;
static inline unsigned long long xr(void){ rng^=rng<<13; rng^=rng>>7; rng^=rng<<17; return rng; }
static inline int rnd(int n){ return (int)(xr()%(unsigned long long)n); }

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
static void seed_dihedral(void){
  int el[N][2], idx[2][10], k=0,a,i,j;
  for(a=0;a<2;a++) for(i=0;i<10;i++){ el[k][0]=a; el[k][1]=i; idx[a][i]=k; k++; }
  for(i=0;i<N;i++) for(j=0;j<N;j++){
    int a1=el[i][0],i1=el[i][1],b=el[j][0],j1=el[j][1];
    int aa=a1^b; int ii=((i1 + ((a1==0)?j1:-j1))%10+10)%10;
    L[i][j]=idx[aa][ii];
  }
}

/* exhaustive best single 2-row trade improvement. returns 1 if improved */
static int improve_once(int include2){
  long long bestdelta=0; int bi=-1,bj=-1,bmask=0,bncyc=0;
  static int colsSave[N];
  int i,j;
  for(i=0;i<N;i++) for(j=i+1;j<N;j++){
    int inv[N], perm[N], s,c;
    for(c=0;c<N;c++) inv[L[i][c]]=c;
    for(s=0;s<N;s++) perm[s]=L[j][inv[s]];
    int seen[N]; memset(seen,0,sizeof(seen));
    int cycOf[N], cycLen[N], ncyc=0;
    for(s=0;s<N;s++) if(!seen[s]){
      int len=0,t=s;
      do{ seen[t]=1; cycOf[t]=ncyc; len++; t=perm[t]; } while(t!=s);
      cycLen[ncyc]=len; ncyc++;
    }
    int elig[N], ne=0;
    for(int k=0;k<ncyc;k++) if(cycLen[k]>=3 || (include2&&cycLen[k]==2)) elig[ne++]=k;
    if(ne==0) continue;
    long long before = cnt[i][j];
    for(long long mask=1; mask < (1LL<<ne); mask++){
      /* build columns */
      int chosen[N]; memset(chosen,0,sizeof(chosen));
      for(int q=0;q<ne;q++) if(mask>>q & 1) chosen[elig[q]]=1;
      int cols[N], ncols=0;
      for(s=0;s<N;s++) if(chosen[cycOf[s]]) cols[ncols++]=inv[s];
      for(int k2=0;k2<ncols;k2++){ c=cols[k2]; int tmp=L[i][c]; L[i][c]=L[j][c]; L[j][c]=tmp; }
      long long d = -before + paircount(L[i],L[j]);
      for(int k=0;k<N;k++){ if(k==i||k==j) continue;
        int a1,b1; if(k<i){a1=k;b1=i;}else{a1=i;b1=k;}
        d += -cnt[a1][b1] + paircount(L[a1],L[b1]);
        if(k<j){a1=k;b1=j;}else{a1=j;b1=k;}
        d += -cnt[a1][b1] + paircount(L[a1],L[b1]);
      }
      /* revert */
      for(int k2=0;k2<ncols;k2++){ c=cols[k2]; int tmp=L[i][c]; L[i][c]=L[j][c]; L[j][c]=tmp; }
      if(d>bestdelta){ bestdelta=d; bi=i;bj=j;bmask=mask;bncyc=ne; memcpy(colsSave,cols,sizeof(int)*ncols); colsSave[N-1]=ncols; }
    }
  }
  if(bestdelta<=0) return 0;
  /* reapply best */
  int i2=bi,j2=bj;
  int inv[N], perm[N], s,c;
  for(c=0;c<N;c++) inv[L[i2][c]]=c;
  for(s=0;s<N;s++) perm[s]=L[j2][inv[s]];
  int seen[N]; memset(seen,0,sizeof(seen));
  int cycOf[N], cycLen[N], ncyc=0;
  for(s=0;s<N;s++) if(!seen[s]){ int len=0,t=s; do{ seen[t]=1; cycOf[t]=ncyc; len++; t=perm[t]; } while(t!=s); cycLen[ncyc]=len; ncyc++; }
  int elig[N], ne=0;
  for(int k=0;k<ncyc;k++) if(cycLen[k]>=3 || (include2&&cycLen[k]==2)) elig[ne++]=k;
  int chosen[N]; memset(chosen,0,sizeof(chosen));
  for(int q=0;q<ne;q++) if(bmask>>q & 1) chosen[elig[q]]=1;
  int cols[N], ncols=0;
  for(s=0;s<N;s++) if(chosen[cycOf[s]]) cols[ncols++]=inv[s];
  for(int k2=0;k2<ncols;k2++){ c=cols[k2]; int tmp=L[i2][c]; L[i2][c]=L[j2][c]; L[j2][c]=tmp; }
  fullrecount();
  fprintf(stderr,"  improve by %lld -> %lld\n",bestdelta,total);
  return 1;
}

int main(int argc,char**argv){
  const char* out = (argc>1)?argv[1]:"/work/solution.txt";
  int maxtime = (argc>2)?atoi(argv[2]):30;
  rng = 88172645463325252ULL;
  for(int q=0;q<10;q++) xr();
  seed_dihedral();
  fullrecount();
  fprintf(stderr,"start %lld\n",total);
  clock_t t0=clock();
  int steps=0;
  while(1){
    if((double)(clock()-t0)/CLOCKS_PER_SEC > maxtime) break;
    if(!improve_once(1)) break;
    steps++;
    write_solution(out,L);
  }
  fprintf(stderr,"done steps=%d total=%lld\n",steps,total);
  write_solution(out,L);
  return 0;
}
