#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int x[N+1];
static long long energy(void){
  long long E=0; int d,m,t;
  for(d=1;d<=N;d++){ t=0; for(m=1;m<=N/d;m++){ t+=x[m*d]; E+=(long long)t*t; } }
  return E;
}
#define K 8
static double ba[K],bb[K]; static long long be[K];
static int cnt=0;
static void offer(long long E,double a,double b){
  int i,j;
  for(i=0;i<cnt;i++) if(fabs(ba[i]-a)+fabs(bb[i]-b)<0.02) { if(E<be[i]){be[i]=E;ba[i]=a;bb[i]=b;} return; }
  if(cnt<K){ ba[cnt]=a;bb[cnt]=b;be[cnt]=E;cnt++; return; }
  int worst=0; for(i=1;i<K;i++) if(be[i]>be[worst]) worst=i;
  if(E<be[worst]){be[worst]=E;ba[worst]=a;bb[worst]=b;}
}
int main(int argc,char**argv){
  int M = argc>1?atoi(argv[1]):200;
  int i,j,k;
  for(i=1;i<M;i++) for(j=1;j<M;j++){
    double a=(double)i/M, b=(double)j/M;
    for(k=1;k<=N;k++){ long long v=((long long)floor((k-1)*a)+(long long)floor((k-1)*b)); x[k]=(v&1)?-1:1; }
    offer(energy(),a,b);
  }
  for(i=0;i<cnt;i++){
    printf("seed %d E %lld a %.5f b %.5f\n",i,be[i],ba[i],bb[i]);
    for(k=1;k<=N;k++){ long long v=((long long)floor((k-1)*ba[i])+(long long)floor((k-1)*bb[i])); x[k]=(v&1)?-1:1; }
    char fn[64]; sprintf(fn,"s2d_%d.txt",i);
    FILE*f=fopen(fn,"w"); for(k=1;k<=N;k++) fputc(x[k]>0?'+':'-',f); fputc('\n',f); fclose(f);
  }
  return 0;
}
