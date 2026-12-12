#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define A 7
#define B 8
#define C 9
#define N (A*B*C)
int nb[N][6];
int pos[N], adjIn[N];
int path[N], plen;
int best[N], blen;
static unsigned long long rs;
static inline unsigned rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>32); }
int ID(int x,int y,int z){return (x*B+y)*C+z;}
void save(){
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<blen;i++){int id=best[i];int z=id%C;int y=(id/C)%B;int x=id/(B*C);fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f);
}
int main(int argc,char**argv){
  double tl = argc>1?atof(argv[1]):10.0;
  int K = argc>2?atoi(argv[2]):8;
  rs = argc>3?strtoull(argv[3],0,10):12345;
  for(int x=0;x<A;x++)for(int y=0;y<B;y++)for(int z=0;z<C;z++){
    int id=ID(x,y,z),k=0;
    int xs[2]={((x+1)%A),((x+A-1)%A)};
    int ys[2]={((y+1)%B),((y+B-1)%B)};
    int zs[2]={((z+1)%C),((z+C-1)%C)};
    nb[id][k++]=ID(xs[0],y,z);nb[id][k++]=ID(xs[1],y,z);
    nb[id][k++]=ID(x,ys[0],z);nb[id][k++]=ID(x,ys[1],z);
    nb[id][k++]=ID(x,y,zs[0]);nb[id][k++]=ID(x,y,zs[1]);
  }
  memset(pos,-1,sizeof pos); memset(adjIn,0,sizeof adjIn);
  blen=0;
  clock_t t0=clock();
  long long iter=0;
  while(1){
    // restart
    for(int i=0;i<plen;i++){int w=path[i];pos[w]=-1;for(int j=0;j<6;j++)adjIn[nb[w][j]]--;}
    plen=0;
    int s=rnd()%N; path[plen++]=s; pos[s]=0; for(int j=0;j<6;j++)adjIn[nb[s][j]]++;
    while(1){
      int c1[6],n1=0,c2[6],n2=0;
      int e1=path[plen-1], e2=path[0];
      for(int j=0;j<6;j++){int w=nb[e1][j]; if(pos[w]<0&&adjIn[w]==0)c1[n1++]=w;}
      for(int j=0;j<6;j++){int w=nb[e2][j]; if(pos[w]<0&&adjIn[w]==0)c2[n2++]=w;}
      if(n1+n2==0)break;
      int w;
      if(n1&&n2){ if(rnd()&1) w=c1[rnd()%n1]; else w=c2[rnd()%n2]; }
      else if(n1) w=c1[rnd()%n1]; else w=c2[rnd()%n2];
      if(pos[w]>=0) continue;
      // check if w adjacent to e2 (if extending at e1) -> would create chord with e2 only if plen>=2? e2 is path[0]; w adjacent to e2 is allowed only if plen==1
      // adjIn[w]==0 already ensures w has no neighbor in path, including e2 unless plen==1 where e2==e1
      if(w==e1||w==e2) continue;
      if(n1&&n2){ }
      // decide end: if w in c1 set (adjacent to e1) -> append at e1
      int atE1=0;
      for(int j=0;j<n1;j++)if(c1[j]==w){atE1=1;break;}
      if(atE1){ path[plen++]=w; pos[w]=plen-1; }
      else { // prepend at e2: shift? use deque -> instead store path with offset
        // simple: memmove
        memmove(path+1,path,plen*sizeof(int)); plen++; path[0]=w;
        for(int i=0;i<plen;i++)pos[path[i]]=i;
      }
      for(int j=0;j<6;j++)adjIn[nb[w][j]]++;
    }
    iter++;
    if(plen>blen){blen=plen;memcpy(best,path,plen*sizeof(int));save();fprintf(stderr,"best %d at iter %lld t=%.2f\n",blen,iter,(double)(clock()-t0)/CLOCKS_PER_SEC);}
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tl)break;
  }
  printf("final best %d iters %lld\n",blen,iter);
  return 0;
}
