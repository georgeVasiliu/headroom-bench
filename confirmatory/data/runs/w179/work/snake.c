#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 504
int nb[N][6];
int A[1200];
int pos[N];
int lo, hi;
int best_len = 0;
int best_path[600];
unsigned long long rngstate = 88172645463325252ULL;

static inline unsigned long long rnd(void){
  rngstate ^= rngstate << 13; rngstate ^= rngstate >> 7; rngstate ^= rngstate << 17;
  return rngstate;
}
static inline int rndn(int n){ return (int)(rnd() % (unsigned long long)n); }

void build(void){
  for(int z=0;z<9;z++)for(int y=0;y<8;y++)for(int x=0;x<7;x++){
    int v = x + 7*(y + 8*z);
    nb[v][0] = ((x+1)%7) + 7*(y+8*z);
    nb[v][1] = ((x+6)%7) + 7*(y+8*z);
    nb[v][2] = x + 7*(((y+1)%8)+8*z);
    nb[v][3] = x + 7*(((y+7)%8)+8*z);
    nb[v][4] = x + 7*(y+8*((z+1)%9));
    nb[v][5] = x + 7*(y+8*((z+8)%9));
  }
}

void save_best(void){
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<best_len;i++){
    int v=best_path[i];
    fprintf(f,"%d %d %d\n", v%7, (v/7)%8, v/56);
  }
  fclose(f);
}

static inline void reverse_seg(int a,int b){
  while(a<b){
    int ta=A[a], tb=A[b];
    A[a]=tb; pos[tb]=a;
    A[b]=ta; pos[ta]=b;
    a++; b--;
  }
}

int main(int argc,char**argv){
  double tlimit = argc>1? atof(argv[1]) : 10.0;
  if(argc>2) rngstate ^= (unsigned long long)atoll(argv[2])*0x9E3779B97F4A7C15ULL + 12345;
  long long stuckT = argc>3? atoll(argv[3]) : 200000;
  build();
  clock_t start = clock();
  memset(pos,-1,sizeof(pos));
  lo = 600; hi = 599;
  int s = rndn(N);
  A[++hi]=s; pos[s]=hi;
  long long iters=0, lastExt=0, restarts=0;
  while(1){
    if((iters & 1023)==0){
      double el = (double)(clock()-start)/CLOCKS_PER_SEC;
      if(el > tlimit) break;
    }
    iters++;
    int side = (int)(rnd()&1);
    int ep = side? A[lo] : A[hi];
    int u = nb[ep][rndn(6)];
    int L = hi-lo+1;
    if(pos[u] < 0){
      if(side){ lo--; A[lo]=u; pos[u]=lo; }
      else { hi++; A[hi]=u; pos[u]=hi; }
      L++;
      lastExt = iters;
      if(L > best_len){
        best_len=L;
        memcpy(best_path, A+lo, L*sizeof(int));
        save_best();
        fprintf(stderr,"%lld best %d iters=%lld restarts=%lld t=%.2f\n",(long long)0,best_len,iters,restarts,(double)(clock()-start)/CLOCKS_PER_SEC);
      }
    } else {
      int j = pos[u];
      if(side) reverse_seg(lo, j-1);
      else     reverse_seg(j+1, hi);
    }
    if(iters - lastExt > stuckT){
      // restart
      restarts++;
      if((rnd()&3)==0 || best_len==0){
        // from scratch
        memset(pos,-1,sizeof(pos));
        lo=600; hi=599;
        int v=rndn(N);
        A[++hi]=v; pos[v]=hi;
      } else {
        // from best truncated
        int k = 1 + rndn(25);
        if(k > best_len) k = best_len;
        int keep = best_len - k;
        memset(pos,-1,sizeof(pos));
        lo=600; hi=599;
        for(int i=0;i<keep;i++){ int v=best_path[i]; A[++hi]=v; pos[v]=hi; }
        if(keep==0){ int v=rndn(N); A[++hi]=v; pos[v]=hi; }
      }
      lastExt = iters;
    }
  }
  printf("final best %d iters=%lld restarts=%lld\n",best_len,iters,restarts);
  return 0;
}
