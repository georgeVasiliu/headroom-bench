#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 504
static const int D[3]={7,8,9};
static int nbr[N][6];
static int used[N];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return (unsigned)(rs>>32);}
static double rndf(void){return (rnd()&0xFFFFFF)/(double)0x1000000;}

static int bestLen=0, bestPath[N];
static int curLen=0, curPath[N];

static int adj(int a,int b){for(int i=0;i<6;i++)if(nbr[a][i]==b)return 1;return 0;}

/* candidates for endpoint e: unused u, N(u) cap used subset of {e, allow} */
static int candn(int e,int *out,int allow){
  int n=0;
  for(int i=0;i<6;i++){
    int u=nbr[e][i]; if(used[u])continue; int ok=1;
    for(int j=0;j<6;j++){int w=nbr[u][j]; if(w!=e&&w!=allow&&used[w]){ok=0;break;}}
    if(ok){ if(out)out[n]=u; n++; }
  }
  return n;
}
static int onwards(int u,int allow){
  /* count candidates from u, ignoring used[u] itself */
  int n=0;
  for(int i=0;i<6;i++){
    int x=nbr[u][i]; if(used[x])continue; int ok=1;
    for(int j=0;j<6;j++){int w=nbr[x][j]; if(w!=u&&w!=allow&&used[w]){ok=0;break;}}
    if(ok)n++;
  }
  return n;
}
static void save(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<bestLen;i++){int v=bestPath[i];fprintf(f,"%d %d %d\n",v/72,(v/9)%8,v%9);}
  fclose(f);
}
/* grow array at back; arr[0..*len-1]; end=arr[*len-1]; allow extra */
static int growback(int *arr,int *len,double prand,int allow){
  int grew=0;
  for(;;){
    int e=arr[*len-1];
    int c[6];int n=candn(e,c,allow);
    if(!n)return grew;
    int u;
    if(rndf()<prand)u=c[rnd()%n];
    else{int bc=1<<30,bi=0;for(int i=0;i<n;i++){int o=onwards(c[i],allow);if(o<bc){bc=o;bi=i;}}u=c[bi];}
    arr[(*len)++]=u;used[u]=1;grew=1;
  }
}
static int growfront(int *arr,int *len,double prand){
  int grew=0;
  for(;;){
    int e=arr[0];
    int c[6];int n=candn(e,c,-1);
    if(!n)return grew;
    int u;
    if(rndf()<prand)u=c[rnd()%n];
    else{int bc=1<<30,bi=0;for(int i=0;i<n;i++){int o=onwards(c[i],-1);if(o<bc){bc=o;bi=i;}}u=c[bi];}
    memmove(arr+1,arr,(*len)*sizeof(int));
    arr[0]=u;(*len)++;used[u]=1;grew=1;
  }
}

static int LA[600],LB[600];

int main(int argc,char**argv){
  double tl = argc>1?atof(argv[1]):10.0;
  if(argc>2) rs = strtoull(argv[2],0,10)*2654435761ULL+12345;
  for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){
    int v=(x*8+y)*9+z; int k=0;
    for(int d=0;d<3;d++)for(int s=-1;s<=1;s+=2){
      int w[3]={x,y,z}; w[d]=(w[d]+s+D[d])%D[d];
      nbr[v][k++]=(w[0]*8+w[1])*9+w[2];
    }
  }
  clock_t t0=clock();
  long iter=0;
  /* phase1: greedy restarts */
  while(1){
    iter++;
    int s=rnd()%N; used[s]=1; LA[0]=s;int la=1;
    growback(LA,&la,rndf()<0.3?0.1:0.0,-1);
    growfront(LA,&la,0.0);
    if(la>bestLen){bestLen=la;memcpy(bestPath,LA,4*la);save();}
    for(int i=0;i<la;i++)used[LA[i]]=0;
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tl*0.25)break;
  }
  memcpy(curPath,bestPath,4*bestLen);curLen=bestLen;
  fprintf(stderr,"phase1 best=%d\n",bestLen);
  /* phase2: ruin&recreate */
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
    iter++;
    int m=curLen;
    /* copy cur into LA as base */
    memcpy(LA,curPath,4*m);
    for(int i=0;i<m;i++)used[LA[i]]=1;
    int la,lb=0;
    int mode=rnd()%100;
    if(mode<70 && m>6){
      /* remove middle/prefix/suffix segment [i..j] */
      int i=rnd()%m; int j=i+rnd()%(m-i);
      /* keep left [0..i-1] and right reversed [j+1..m-1] */
      la=i;
      for(int k=m-1;k>j;k--){LB[lb++]=LA[k];}
      /* clear used of removed */
      for(int k=i;k<=j;k++)used[LA[k]]=0;
    } else if(mode<85 && m>3){
      /* remove suffix */
      int k=1+rnd()%(m/3>0?m/3:1);
      la=m-k;
      for(int q=la;q<m;q++)used[LA[q]]=0;
    } else {
      /* remove prefix */
      int k=1+rnd()%(m/3>0?m/3:1);
      la=m-k;
      memmove(LA,LA+k,(m-k)*sizeof(int));
      for(int q=0;q<k;q++)used[curPath[q]]=0;
    }
    double prand = (rnd()%3==0)?0.05:0.0;
    if(lb==0){
      /* single segment: grow both ends */
      growback(LA,&la,prand,-1);
      growfront(LA,&la,prand);
      /* alternate once more */
      growback(LA,&la,prand,-1);
      growfront(LA,&la,prand);
    } else {
      /* two fronts with possible connection */
      for(;;){
        if(la>0&&lb>0&&adj(LA[la-1],LB[lb-1])){
          if(rndf()<0.15){ /* keep growing one side forbidding other end */
            int side=rnd()&1;
            if(side){growback(LA,&la,prand,-1);}else{growback(LB,&lb,prand,-1);}
            continue;
          }
          break;
        }
        int ca[6],cb[6];
        int na=candn(LA[la-1],ca,LB[lb-1]);
        int nb=candn(LB[lb-1],cb,LA[la-1]);
        if(!na&&!nb)break;
        int side;
        if(!na)side=2;else if(!nb)side=1;else if(na<nb)side=1;else if(nb<na)side=2;else side=(rnd()&1)?1:2;
        int *arr,*len;int *cs,nc,allow,other;
        if(side==1){arr=LA;len=&la;cs=ca;nc=na;allow=LB[lb-1];other=LA[la-1];}
        else{arr=LB;len=&lb;cs=cb;nc=nb;allow=LA[la-1];other=LB[lb-1];}
        (void)other;
        int u;
        if(rndf()<prand)u=cs[rnd()%nc];
        else{int bc=1<<30,bi=0;for(int i=0;i<nc;i++){int o=onwards(cs[i],allow);if(o<bc){bc=o;bi=i;}}u=cs[bi];}
        arr[(*len)++]=u;used[u]=1;
      }
      /* if connected: build full path LA + reverse(LB) */
      if(la>0&&lb>0&&adj(LA[la-1],LB[lb-1])){
        for(int k=0;k<lb;k++)LA[la+k]=LB[lb-1-k];
        la+=lb;
        growback(LA,&la,0.0,-1);
        growfront(LA,&la,0.0);
      } else {
        /* no connection: take the better single piece, try extend */
        if(la<lb){memcpy(LA,LB,4*lb);la=lb;}
        growback(LA,&la,prand,-1);
        growfront(LA,&la,prand);
      }
    }
    int len=la;
    if(len>bestLen){bestLen=len;memcpy(bestPath,LA,4*len);save();}
    if(len>=curLen){curLen=len;memcpy(curPath,LA,4*len);}
    else if(iter%500==0){curLen=bestLen;memcpy(curPath,bestPath,4*bestLen);}
    for(int i=0;i<la;i++)used[LA[i]]=0;
    for(int i=0;i<lb;i++)used[LB[i]]=0;
  }
  fprintf(stderr,"final best=%d iters=%ld\n",bestLen,iter);
  return 0;
}
