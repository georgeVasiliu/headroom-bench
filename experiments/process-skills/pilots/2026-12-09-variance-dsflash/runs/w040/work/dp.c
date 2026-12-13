#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
#define INF 1000000000
int D[8],nD,B,R;
int cur[4000000],nxt[4000000];
int main(int argc,char**argv){
  nD=argc-2; B=atoi(argv[1]);
  for(int i=0;i<nD;i++) D[i]=atoi(argv[2+i]);
  R=2*B+1;
  long long sz=1; for(int i=0;i<nD;i++) sz*=R;
  if(sz>4000000){ printf("too big\n"); return 1; }
  for(long long i=0;i<sz;i++) cur[i]=INF;
  /* start state: all zero, n=0 */
  long long z=0; for(int i=0;i<nD;i++) z+= (long long)B;
  long long start=0,pw=1; for(int i=0;i<nD;i++){ start+=(long long)B*pw; pw*=R; }
  cur[start]=0;
  for(int n=1;n<=N;n++){
    /* which coordinates update */
    int idx[8],k=0;
    for(int i=0;i<nD;i++) if(n%D[i]==0) idx[k++]=i;
    for(long long s=0;s<sz;s++) nxt[s]=INF;
    for(long long s=0;s<sz;s++){
      int c=cur[s]; if(c==INF) continue;
      /* decode */
      int co[8]; long long t=s;
      for(int i=0;i<nD;i++){ co[i]=(int)(t%R)-B; t/=R; }
      for(int sg=-1;sg<=1;sg+=2){
        int add=0; long long ns=s;
        long long p=1;
        for(int j=0;j<k;j++){ int i=idx[j]; int v=co[i]+sg; add+=v*v; }
        /* encode: recompute powers */
        p=1;
        for(int j=0;j<k;j++){ int i=idx[j]; ns += (long long)sg*p; p*=1; }
        /* simpler: encode fully */
        long long enc=0,q=1;
        for(int i=0;i<nD;i++){ int v=co[i]; for(int j=0;j<k;j++) if(idx[j]==i) v+=sg; if(v<-B||v>B){enc=-1;break;} enc+=(long long)(v+B)*q; q*=R; }
        if(enc<0) continue;
        int nv=c+add;
        if(nv<nxt[enc]) nxt[enc]=nv;
      }
    }
    memcpy(cur,nxt,sz*sizeof(int));
  }
  int best=INF;
  for(long long s=0;s<sz;s++) if(cur[s]<best) best=cur[s];
  printf("Dset:");
  for(int i=0;i<nD;i++) printf(" %d",D[i]);
  printf("  B=%d  min= %d\n",B,best);
  return 0;
}
