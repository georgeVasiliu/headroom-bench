/* Column-arc construction via DFS over arc lengths along a fixed column order.
   State: ell[0..i-1] chosen; arc starts S determined by prefix sums.
   Constraint: conflict pairs must have disjoint arcs.  Maximize sum ell. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int D[3], fib,ua,va, NA,NB,NC,LF;
static int ci[700],cj[700], posc[64][64];
static int conf[700][8], nconf[700];
static int ell[700], S[700];
static int bestTot=0, bestEll[700];
static long long nodes=0, nodeLimit;
static unsigned long long rs=1;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned long long)n); }

static int disjoint(int s1,int l1,int s2,int l2){
  /* cyclic intervals in Z_LF */
  int a[16],b[16],k;
  memset(a,0,sizeof(a)); memset(b,0,sizeof(b));
  for(k=0;k<l1;k++) a[(s1+k)%LF]=1;
  for(k=0;k<l2;k++) b[(s2+k)%LF]=1;
  for(k=0;k<LF;k++) if(a[k]&&b[k]) return 0;
  return 1;
}

static int order[700]; /* try order of ell values */

static int maxDepth=0;
static int dfs(int i){
  if(nodes++>nodeLimit) return 0;
  if(i>maxDepth){ maxDepth=i; }
  if(i==NC){
    int t=0,k; for(k=0;k<NC;k++) t+=ell[k];
    if(t>bestTot){ bestTot=t; memcpy(bestEll,ell,NC*sizeof(int));
      fprintf(stderr,"node=%lld tot=%d\n",nodes,t); }
    return 1;
  }
  int t,ok=0;
  int ord[16]; int nt=LF-1,k2;
  for(k2=0;k2<nt;k2++) ord[k2]=k2+1;
  for(k2=nt-1;k2>0;k2--){ int q=rndi(k2+1); int tmp=ord[k2]; ord[k2]=ord[q]; ord[q]=tmp; }
  for(t=0;t<nt;t++){
    int l=ord[t];
    ell[i]=l;
    S[i]=(i==0)?0:(S[i-1]+ell[i-1]-1)%LF;
    int good=1,j;
    for(j=0;j<nconf[i];j++){ int p=conf[i][j]; if(p<i){ if(!disjoint(S[i],ell[i],S[p],ell[p])){ good=0; break; } } }
    if(good){ if(dfs(i+1)) ok=1; }
    if(nodes>nodeLimit) return ok;
  }
  return ok;
}

int main(int argc,char**argv){
  D[0]=atoi(argv[1]); D[1]=atoi(argv[2]); D[2]=atoi(argv[3]);
  fib=atoi(argv[4]);
  nodeLimit=atoll(argv[5]);
  rs=strtoull(argv[6],0,10)*2654435761ULL+1234567ULL; if(!rs)rs=1;
  const char*out=argv[7];
  int greedy=argc>8?atoi(argv[8]):1;
  ua=(fib+1)%3; va=(fib+2)%3;
  NA=D[ua]; NB=D[va]; LF=D[fib]; NC=NA*NB;
  int i,j,k,idx=0;
  for(i=0;i<NA;i++){
    if(i%2==0){ for(j=0;j<NB;j++){ ci[idx]=i; cj[idx]=j; posc[i][j]=idx; idx++; } }
    else { for(j=NB-1;j>=0;j--){ ci[idx]=i; cj[idx]=j; posc[i][j]=idx; idx++; } }
  }
  for(i=0;i<NC;i++) nconf[i]=0;
  for(i=0;i<NC;i++){
    int a=ci[i],b=cj[i]; int nb2[4][2],m2=0;
    nb2[m2][0]=(a+1)%NA; nb2[m2][1]=b; m2++;
    nb2[m2][0]=(a+NA-1)%NA; nb2[m2][1]=b; m2++;
    nb2[m2][0]=a; nb2[m2][1]=(b+1)%NB; m2++;
    nb2[m2][0]=a; nb2[m2][1]=(b+NB-1)%NB; m2++;
    for(k=0;k<m2;k++){ int p=posc[nb2[k][0]][nb2[k][1]]; if(abs(p-i)!=1) conf[i][nconf[i]++]=p; }
  }
  /* value try order: greedy largest-first, or shuffled */
  for(i=0;i<LF-1;i++) order[i]=LF-1-i;
  if(!greedy){
    for(i=0;i<LF-1;i++) order[i]=i+1;
    for(i=LF-2;i>0;i--){ int t=rndi(i+1); int tmp=order[i]; order[i]=order[t]; order[t]=tmp; }
  }
  long long restarts = argc>9? atoll(argv[9]) : 1;
  long long r;
  for(r=0;r<restarts;r++){
    nodes=0; maxDepth=0;
    dfs(0);
    fprintf(stderr,"restart %lld best=%d maxDepth=%d\n",r,bestTot,maxDepth);
    if(bestTot>=NC*4) break;
  }
  printf("BEST %d nodes=%lld\n",bestTot,nodes);
  FILE*f=fopen(out,"w");
  if(bestTot>0){
    memcpy(ell,bestEll,NC*sizeof(int));
    S[0]=0; for(i=1;i<NC;i++) S[i]=(S[i-1]+ell[i-1]-1)%LF;
    for(i=0;i<NC;i++){ int a=ci[i],b=cj[i];
      for(k=0;k<ell[i];k++){ int c[3]; c[ua]=a; c[va]=b; c[fib]=(S[i]+k)%LF; fprintf(f,"%d %d %d\n",c[0],c[1],c[2]); } }
  }
  fclose(f);
  return 0;
}
