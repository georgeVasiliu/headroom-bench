#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
static int nbr[N][6];
static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}
static int used[N];
static int cnt[N];
static int dq[2*N];
static int best=0,bestpath[N];
static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}
static long long nodes=0, nodelimit=0;
static int stopped=0;
static int q[N]; static int stamp=0; static int markstamp[N];
static int ordmode=0, both=0, tag=0;

static void addv(int u){used[u]=1;for(int i=0;i<6;i++)cnt[nbr[u][i]]++;}
static void remv(int u){used[u]=0;for(int i=0;i<6;i++)cnt[nbr[u][i]]--;}

/* reachable free count + leaf count */
static int reach(int u,int*leaves){
  stamp++;
  int head=0,tail=0,tot=0,lf=0;
  for(int i=0;i<6;i++){
    int w=nbr[u][i];
    if(!used[w]&&cnt[w]==1){markstamp[w]=stamp;q[tail++]=w;tot++;}
  }
  while(head<tail){
    int v=q[head++];
    int dg=0;
    for(int i=0;i<6;i++){
      int w=nbr[v][i];
      if(!used[w] && cnt[w]==0){dg++; if(markstamp[w]!=stamp){markstamp[w]=stamp;q[tail++]=w;tot++;}}
    }
    if(dg<=1)lf++;
  }
  *leaves=lf;
  return tot;
}

static void savebest(){
  char tmp[64]; sprintf(tmp,"/work/c/b3_%d_%d.txt",tag,best);
  FILE*f=fopen(tmp,"w");
  for(int i=0;i<best;i++){int v=bestpath[i];int z=v%NZ,y=(v/NZ)%NY,x=v/(NZ*NY);fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f);
}

static void dfs(int lo,int hi){
  int m=hi-lo;
  if(m>best){best=m;memcpy(bestpath,dq+lo,sizeof(int)*m);savebest();}
  if(++nodes>nodelimit){stopped=1;return;}
  int eA=dq[lo], eB=dq[hi-1];
  int ncA=0,ncB=0;
  for(int i=0;i<6;i++){int w=nbr[eA][i];if(!used[w]&&cnt[w]==1)ncA++;}
  for(int i=0;i<6;i++){int w=nbr[eB][i];if(!used[w]&&cnt[w]==1)ncB++;}
  if(ncA==0&&ncB==0)return;
  int lv;
  int r=reach(eA,&lv);
  int r2=reach(eB,&lv);
  int bound = m + (r>r2?r:r2);
  if(bound<=best)return;
  int e,atfront;
  if(!both) { e=eB; atfront=0; }
  else {
    if(ncA==0){e=eB;atfront=0;}
    else if(ncB==0){e=eA;atfront=1;}
    else if(ncA<ncB){e=eA;atfront=1;}
    else if(ncB<ncA){e=eB;atfront=0;}
    else { e = (xr()&1)?eA:eB; atfront=(e==eA); }
  }
  int cand[6],f[6],nc=0;
  for(int i=0;i<6;i++){int w=nbr[e][i];if(!used[w]&&cnt[w]==1){cand[nc++]=w;}}
  for(int i=0;i<nc;i++){
    int w=cand[i],c=0;
    for(int j=0;j<6;j++){int x=nbr[w][j];if(!used[x]&&cnt[x]==0)c++;}
    f[i]=c;
  }
  int mode = ordmode;
  for(int i=0;i<nc;i++){
    int bi=i;
    for(int j=i+1;j<nc;j++){
      int better;
      if(mode==0) better = f[j]<f[bi];
      else if(mode==1) better = f[j]>f[bi];
      else better = 0;
      if(f[j]==f[bi]) better = (xr()&1);
      if(better) bi=j;
    }
    int t=cand[i];cand[i]=cand[bi];cand[bi]=t; t=f[i];f[i]=f[bi];f[bi]=t;
  }
  for(int i=0;i<nc;i++){
    int w=cand[i];
    if(atfront){dq[--lo]=w;addv(w);dfs(lo,hi);remv(w);lo++;}
    else {dq[hi++]=w;addv(w);dfs(lo,hi);remv(w);hi--;}
    if(stopped)return;
  }
}

int main(int argc,char**argv){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z),k=0;
    nbr[v][k++]=vid((x+1)%NX,y,z);nbr[v][k++]=vid((x+NX-1)%NX,y,z);
    nbr[v][k++]=vid(x,(y+1)%NY,z);nbr[v][k++]=vid(x,(y+NY-1)%NY,z);
    nbr[v][k++]=vid(x,y,(z+1)%NZ);nbr[v][k++]=vid(x,y,(z+NZ-1)%NZ);
  }
  double tlimit = argc>1?atof(argv[1]):10.0;
  long long nl = argc>2?atoll(argv[2]):100000;
  ordmode = argc>3?atoi(argv[3]):0;
  both = argc>4?atoi(argv[4]):0;
  tag = argc>5?atoi(argv[5]):0;
  if(argc>6) rngstate = (unsigned long long)atoll(argv[6])*2654435761ULL+12345;
  struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
  int it=0;
  while(1){
    clock_gettime(CLOCK_MONOTONIC,&t1);
    double el = (t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec);
    if(el>tlimit)break;
    memset(used,0,sizeof used);memset(cnt,0,sizeof cnt);
    int s=rnd(N);dq[N]=s;addv(s);stopped=0;nodes=0;nodelimit=nl;
    dfs(N,N+1); it++;
    if(best>0 && (it%3==0)){
      int d = best - 1 - rnd(best/3+1);
      if(d<1)d=1;
      memset(used,0,sizeof used);memset(cnt,0,sizeof cnt);
      int rev=rnd(2);
      for(int i=0;i<d;i++){int v= rev?bestpath[best-1-i]:bestpath[i]; dq[N+i]=v; addv(v);}
      stopped=0;nodes=0; nodelimit=nl;
      dfs(N,N+d);
    }
  }
  printf("FINAL %d it %d (mode %d both %d nl %lld)\n",best,it,ordmode,both,nl);
  return 0;
}
