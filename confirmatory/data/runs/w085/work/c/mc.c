#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
int idx(int x,int y,int z){return x*NY*NZ+y*NZ+z;}
int nb[N][6];
int inpath[N], blocked[N], path[N];
int best=0, bestpath[N];
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
void push(int w){
  inpath[w]=1;
  for(int k=0;k<6;k++) blocked[nb[w][k]]++;
}
void pop(int w){
  inpath[w]=0;
  for(int k=0;k<6;k++) blocked[nb[w][k]]--;
}
int ncand(int v,int*c){int n=0;for(int k=0;k<6;k++){int w=nb[v][k]; if(!inpath[w]&&blocked[w]==1)c[n++]=w;}return n;}
// random rollout from v (v in path already). returns length of extra vertices, leaves state unchanged
int stackv[N]; int sp;
int rollout(int v){
  sp=0; int c[6]; int len=0;
  while(1){
    int n=ncand(v,c); if(!n) break;
    int w=c[rnd()%n];
    push(w); stackv[sp++]=w; v=w; len++;
  }
  while(sp){pop(stackv[--sp]);}
  return len;
}
int main(int argc,char**argv){
  int iters = argc>1?atoi(argv[1]):100;
  int R = argc>2?atoi(argv[2]):1;
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z),k=0;
    nb[v][k++]=idx((x+1)%NX,y,z); nb[v][k++]=idx((x+NX-1)%NX,y,z);
    nb[v][k++]=idx(x,(y+1)%NY,z); nb[v][k++]=idx(x,(y+NY-1)%NY,z);
    nb[v][k++]=idx(x,y,(z+1)%NZ); nb[v][k++]=idx(x,y,(z+NZ-1)%NZ);
  }
  for(int it=0; it<iters; it++){
    memset(inpath,0,sizeof(inpath)); memset(blocked,0,sizeof(blocked));
    int len=0; int v=(int)(rnd()%N); path[len++]=v; push(v);
    int c[6];
    while(1){
      int n=ncand(v,c); if(!n) break;
      int bw=-1, bs=-1;
      for(int t=0;t<n;t++){
        int w=c[t]; push(w);
        int sc=0;
        for(int r=0;r<R;r++) sc+=rollout(w);
        pop(w);
        if(sc>bs||(sc==bs&&(rnd()&1))){bs=sc;bw=w;}
      }
      path[len++]=bw; push(bw); v=bw;
    }
    if(len>best){best=len; memcpy(bestpath,path,sizeof(int)*len);
      FILE*f=fopen("best.txt","w");
      for(int i=0;i<len;i++){int q=bestpath[i];fprintf(f,"%d %d %d\n",q/(NY*NZ),(q/NZ)%NY,q%NZ);}
      fclose(f);
      printf("it %d best %d\n",it,best); fflush(stdout);}
  }
  printf("FINAL %d\n",best);
  return 0;
}
