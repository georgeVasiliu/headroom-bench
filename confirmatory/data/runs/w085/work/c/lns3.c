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
int cur[N], curlen;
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
void clearall(){memset(inpath,0,sizeof(inpath));memset(blocked,0,sizeof(blocked));len=0;}
void loadfrom(int*p,int n){clearall();for(int i=0;i<n;i++){path[len++]=p[i];push(p[i]);}}
void savebest(){best=len;memcpy(bestpath,path,sizeof(int)*len);
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<len;i++){int q=path[i];fprintf(f,"%d %d %d\n",q/(NY*NZ),(q/NZ)%NY,q%NZ);}
  fclose(f);printf("best %d\n",best);fflush(stdout);}
int main(int argc,char**argv){
  long long iters=argc>1?atoll(argv[1]):1000000;
  R=argc>2?atoi(argv[2]):1;
  int maxcut=argc>3?atoi(argv[3]):30;
  int temp=argc>4?atoi(argv[4]):2;
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z),k=0;
    nb[v][k++]=idx((x+1)%NX,y,z);nb[v][k++]=idx((x+NX-1)%NX,y,z);
    nb[v][k++]=idx(x,(y+1)%NY,z);nb[v][k++]=idx(x,(y+NY-1)%NY,z);
    nb[v][k++]=idx(x,y,(z+1)%NZ);nb[v][k++]=idx(x,y,(z+NZ-1)%NZ);
  }
  clearall(); path[len++]=(int)(rnd()%N); push(path[len-1]);
  extend_mc(); savebest(); curlen=len; memcpy(cur,path,sizeof(int)*len);
  long long sinceimp=0;
  for(long long it=0;it<iters;it++){
    // perturbation
    if((rnd()%2)) rev();
    int k;
    if((rnd()%10)==0) k=1+(int)(rnd()%(len>1?len-1:1)); else k=1+(int)(rnd()%maxcut);
    if(k>len-1)k=len-1; if(k<1)k=1;
    for(int i=0;i<k;i++)pop(path[--len]);
    extend_mc();
    rev(); extend_mc();
    int better = len>best;
    if(better){savebest();sinceimp=0;} else sinceimp++;
    if(len>curlen || (len==curlen&&(rnd()&1)) || (len>=curlen-temp && (rnd()%4==0))){
      curlen=len;memcpy(cur,path,sizeof(int)*len);
    } else {
      memcpy(path,cur,sizeof(int)*curlen); loadfrom(cur,curlen);
    }
    if(sinceimp>3000){ loadfrom(bestpath,best); curlen=len; memcpy(cur,path,sizeof(int)*len); sinceimp=0;
      if((rnd()%4)==0){ clearall(); path[len++]=(int)(rnd()%N); push(path[len-1]); extend_mc(); curlen=len; memcpy(cur,path,sizeof(int)*len);} }
  }
  printf("FINAL %d\n",best);
  return 0;
}
