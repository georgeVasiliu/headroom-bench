#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
#define INF 1000000000
int D[8],nD,B,R;
int **lay; /* lay[n][state] */
int main(int argc,char**argv){
  nD=argc-2; B=atoi(argv[1]);
  for(int i=0;i<nD;i++) D[i]=atoi(argv[2+i]);
  R=2*B+1;
  long long sz=1; for(int i=0;i<nD;i++) sz*=R;
  lay=malloc((N+1)*sizeof(int*));
  for(int n=0;n<=N;n++){ lay[n]=malloc(sz*sizeof(int)); for(long long s=0;s<sz;s++) lay[n][s]=INF; }
  long long pw=1,start=0; for(int i=0;i<nD;i++){ start+=(long long)B*pw; pw*=R; }
  lay[0][start]=0;
  for(int n=1;n<=N;n++){
    int idx[8],k=0;
    for(int i=0;i<nD;i++) if(n%D[i]==0) idx[k++]=i;
    for(long long s=0;s<sz;s++){
      int c=lay[n-1][s]; if(c==INF) continue;
      int co[8]; long long t=s;
      for(int i=0;i<nD;i++){ co[i]=(int)(t%R)-B; t/=R; }
      for(int sg=-1;sg<=1;sg+=2){
        int add=0; long long enc=0,q=1; int bad=0;
        for(int i=0;i<nD;i++){ int v=co[i]; for(int j=0;j<k;j++) if(idx[j]==i) v+=sg;
          if(v<-B||v>B){bad=1;break;} add+= (i<nD && (k>0)) ? 0:0; enc+=(long long)(v+B)*q; q*=R; }
        if(bad) continue;
        int addc=0; for(int j=0;j<k;j++){ int i=idx[j]; int v=co[i]+sg; addc+=v*v; }
        int nv=c+addc;
        if(nv<lay[n][enc]) lay[n][enc]=nv;
      }
    }
  }
  int best=INF; long long bs=-1;
  for(long long s=0;s<sz;s++) if(lay[N][s]<best){best=lay[N][s];bs=s;}
  printf("min=%d\n",best);
  /* reconstruct */
  int *path=malloc((N+1)*sizeof(int));
  long long s=bs;
  for(int n=N;n>=1;n--){
    int co[8]; long long t=s; for(int i=0;i<nD;i++){co[i]=(int)(t%R)-B;t/=R;}
    int idx[8],k=0; for(int i=0;i<nD;i++) if(n%D[i]==0) idx[k++]=i;
    int addc=0; for(int j=0;j<k;j++){int i=idx[j]; addc+=co[i]*co[i];}
    int found=0;
    for(int sg=-1;sg<=1 && !found;sg+=2){
      long long enc=0,q=1; int bad=0;
      for(int i=0;i<nD;i++){ int v=co[i]; for(int j=0;j<k;j++) if(idx[j]==i) v-=sg; if(v<-B||v>B){bad=1;break;} enc+=(long long)(v+B)*q; q*=R; }
      if(bad) continue;
      if(lay[n-1][enc]!=INF && lay[n-1][enc]+addc==lay[n][s]){ path[n]=sg; s=enc; found=1; }
    }
    if(!found){ printf("recon fail at %d\n",n); return 1; }
  }
  int x[651]; for(int n=1;n<=N;n++) x[n]=path[n];
  long long e1=0,e2=0,t1=0,t2=0;
  for(int n=1;n<=N;n++){ t1+=x[n]; e1+=t1*t1; if(n%2==0){t2+=x[n];e2+=t2*t2;} }
  printf("E1=%lld E2=%lld\n",e1,e2);
  for(int n=1;n<=N;n++) putchar(x[n]>0?'+':'-'); putchar('\n');
  return 0;
}
