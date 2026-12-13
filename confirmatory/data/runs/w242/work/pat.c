#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#define NX 7
#define NY 8
#define NZ 9
#define N 504
static int nb[N][6];
static int cnt[N];
static unsigned char inS[N];
static int path[N];
static inline int idx(int x,int y,int z){ return (x*NY+y)*NZ+z; }
static void build(void){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z),k=0;
    nb[v][k++]=idx((x+1)%NX,y,z); nb[v][k++]=idx((x+NX-1)%NX,y,z);
    nb[v][k++]=idx(x,(y+1)%NY,z); nb[v][k++]=idx(x,(y+NY-1)%NY,z);
    nb[v][k++]=idx(x,y,(z+1)%NZ); nb[v][k++]=idx(x,y,(z+NZ-1)%NZ);
  }
}
static int best=0, bestPat[64], bestL=0, bestPath[N];
/* simulate pattern of length L repeated; return length */
static int sim(int*pat,int L){
  memset(inS,0,N); memset(cnt,0,N*sizeof(int));
  int v=0, s=0;
  path[s++]=v; inS[v]=1; for(int i=0;i<6;i++) cnt[nb[v][i]]++;
  for(int t=0;;t++){
    int w=nb[v][pat[t%L]];
    if(inS[w]||cnt[w]!=1) break;
    v=w; path[s++]=v; inS[v]=1; for(int i=0;i<6;i++) cnt[nb[v][i]]++;
    if(s>=N) break;
  }
  return s;
}
int main(int argc,char**argv){
  build();
  int maxL = argc>1?atoi(argv[1]):7;
  for(int L=3;L<=maxL;L++){
    long long tot=1; for(int i=0;i<L;i++) tot*=6;
    int pat[64];
    for(long long code=0;code<tot;code++){
      long long c=code;
      for(int i=0;i<L;i++){ pat[i]=c%6; c/=6; }
      int s=sim(pat,L);
      if(s>best){ best=s; bestL=L; memcpy(bestPat,pat,sizeof(int)*L); memcpy(bestPath,path,sizeof(int)*s);
        printf("L=%d len=%d pat:",L,s); for(int i=0;i<L;i++) printf(" %d",pat[i]); printf("\n"); fflush(stdout);
        FILE*f=fopen("pat_best.txt","w");
        for(int i=0;i<s;i++){int v=bestPath[i]; fprintf(f,"%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ);} fclose(f);
      }
    }
    fprintf(stderr,"done L=%d best=%d\n",L,best);
  }
  printf("BEST %d\n",best);
  return 0;
}
