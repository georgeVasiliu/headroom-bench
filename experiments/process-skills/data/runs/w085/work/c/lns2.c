#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
int idx(int x,int y,int z){return x*NY*NZ+y*NZ+z;}
int nb[N][6];
int inpath[N], blocked[N], path[N], len;
int best=0, bestpath[N];
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline void push(int w){inpath[w]=1;for(int k=0;k<6;k++)blocked[nb[w][k]]++;}
static inline void pop(int w){inpath[w]=0;for(int k=0;k<6;k++)blocked[nb[w][k]]--;}
static inline int ncand(int v,int*c){int n=0;for(int k=0;k<6;k++){int w=nb[v][k];if(!inpath[w]&&blocked[w]==1)c[n++]=w;}return n;}
int stackv[N];int sp;
int rollout(int v){sp=0;int c[6];int l=0;
  while(1){int n=ncand(v,c);if(!n)break;int w=c[rnd()%n];push(w);stackv[sp++]=w;v=w;l++;}
  while(sp)pop(stackv[--sp]);
  return l;}
int R=1;
void extend_mc(){
  int c[6];
  while(1){
    int v=path[len-1];
    int n=ncand(v,c); if(!n) break;
    int bw=-1,bs=-1;
    for(int t=0;t<n;t++){int w=c[t];push(w);int sc=0;for(int r=0;r<R;r++)sc+=rollout(w);pop(w);
      if(sc>bs||(sc==bs&&(rnd()&1))){bs=sc;bw=w;}}
    path[len++]=bw;push(bw);
  }
}
void rev(){int a=0,b=len-1;while(a<b){int t=path[a];path[a]=path[b];path[b]=t;a++;b--;}}
void savebest(){
  best=len;memcpy(bestpath,path,sizeof(int)*len);
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<len;i++){int q=path[i];fprintf(f,"%d %d %d\n",q/(NY*NZ),(q/NZ)%NY,q%NZ);}
  fclose(f);
  printf("best %d\n",best);fflush(stdout);
}
void clearall(){memset(inpath,0,sizeof(inpath));memset(blocked,0,sizeof(blocked));len=0;}
void restore(){clearall();for(int i=0;i<best;i++){path[len++]=bestpath[i];push(bestpath[i]);}}
int main(int argc,char**argv){
  long long iters=argc>1?atoll(argv[1]):100000;
  R=argc>2?atoi(argv[2]):1;
  int maxcut=argc>3?atoi(argv[3]):30;
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z),k=0;
    nb[v][k++]=idx((x+1)%NX,y,z);nb[v][k++]=idx((x+NX-1)%NX,y,z);
    nb[v][k++]=idx(x,(y+1)%NY,z);nb[v][k++]=idx(x,(y+NY-1)%NY,z);
    nb[v][k++]=idx(x,y,(z+1)%NZ);nb[v][k++]=idx(x,y,(z+NZ-1)%NZ);
  }
  clearall(); addv: path[len++]= (int)(rnd()%N); push(path[len-1]);
  extend_mc(); if(len>best)savebest();
  for(long long it=0;it<iters;it++){
    if((rnd()%8)==0) rev();
    int k=1+(int)(rnd()%maxcut);
    if(k>len-1)k=len-1;
    for(int i=0;i<k;i++)pop(path[--len]);
    extend_mc();
    if(len>best){savebest();}
    else restore();
    if((it%20000)==19999){printf("it %lld best %d\n",it,best);fflush(stdout);}
  }
  printf("FINAL %d\n",best);
  return 0;
}
