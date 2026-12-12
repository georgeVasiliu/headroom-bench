#include <stdio.h>
#include <stdlib.h>
#define N 178
int a[N];
long Ecalc(void){long e=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];e+=(long)c*c;}return e;}
int main(){
 srand(1); long sum=0,mn=1L<<50; int S=4000;
 for(int r=0;r<S;r++){for(int i=0;i<N;i++)a[i]=(rand()&1)?1:-1; long e=Ecalc();sum+=e;if(e<mn)mn=e;}
 printf("random      mean=%.0f min=%ld\n",(double)sum/S,mn);
 sum=0;mn=1L<<50;
 for(int r=0;r<S;r++){for(int i=0;i<N/2;i++){int v=(rand()&1)?1:-1;a[i]=v;a[N-1-i]=-v;} long e=Ecalc();sum+=e;if(e<mn)mn=e;}
 printf("antisymm    mean=%.0f min=%ld\n",(double)sum/S,mn);
 sum=0;mn=1L<<50;
 for(int r=0;r<S;r++){for(int i=0;i<N/2;i++){int v=(rand()&1)?1:-1;a[i]=v;a[N-1-i]=v;} long e=Ecalc();sum+=e;if(e<mn)mn=e;}
 printf("symm        mean=%.0f min=%ld\n",(double)sum/S,mn);
 sum=0;mn=1L<<50;
 for(int r=0;r<S;r++){for(int i=0;i<N/2;i++){int v=(rand()&1)?1:-1;a[i]=v;a[N-1-i]=(i&1)?v:-v;} long e=Ecalc();sum+=e;if(e<mn)mn=e;}
 printf("symm-alt    mean=%.0f min=%ld\n",(double)sum/S,mn);
 /* rotated legendre p=179 length 178, all rotations */
 int p=179; int chi[179]; chi[0]=0; for(int i=1;i<p;i++)chi[i]=-1;
 for(int x=1;x<p;x++)chi[(x*x)%p]=1;
 long best=1L<<50; int br=0;
 for(int r=0;r<p;r++){for(int i=0;i<N;i++){int v=chi[(i+r)%p]; a[i]= v==0?1:v;} long e=Ecalc(); if(e<best){best=e;br=r;}}
 printf("best rotated legendre(178) E=%ld F=%.3f r=%d\n",best,178.0*178.0/(2.0*best),br);
 return 0;}
