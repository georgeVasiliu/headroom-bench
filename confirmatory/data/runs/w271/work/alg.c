#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int n=178;
static signed char s[200], bs[200];
static long bE;
static long energy(signed char*x){
  long E=0;
  for(int k=1;k<n;k++){ int c=0; for(int i=0;i+k<n;i++) c+=x[i]*x[i+k]; E+=(long)c*c; }
  return E;
}
static void consider(signed char*x,const char*tag,int a,int b){
  long E=energy(x);
  if(E<bE){ bE=E; memcpy(bs,x,n); FILE*f=fopen("/work/alg_best.txt","w");
    for(int i=0;i<n;i++) fputc(bs[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
    fprintf(stderr,"new best E=%ld (%s %d %d)\n",E,tag,a,b); }
}
static void legendre(int p,signed char*L){
  char*sq=calloc(p,1);
  for(int i=1;i<p;i++) sq[(long)i*i%p]=1;
  for(int i=0;i<p;i++) L[i] = (i==0||sq[i])?1:-1;
  free(sq);
}
int main(void){
  bE=2657; 
  FILE*fi=fopen("/work/leg.txt","r"); int i=0,ch;
  while((ch=fgetc(fi))!=EOF&&i<n){ if(ch=='+')bs[i++]=1; else if(ch=='-')bs[i++]=-1; }
  fclose(fi);
  signed char L[300], t[300];
  /* Family A: legendre 179, rotate, delete one */
  legendre(179,L);
  for(int r=0;r<179;r++){
    for(int d=0;d<179;d++){
      int k=0; for(int j=0;j<179;j++){ int idx=(j+r)%179; if(j!=d) t[k++]=L[idx]; }
      if(k!=n) continue;
      long E=energy(t); if(E<bE){bE=E;memcpy(bs,t,n);}
    }
  }
  fprintf(stderr,"A done bE=%ld\n",bE);
  /* Family B: legendre 89 doubled */
  legendre(89,L);
  for(int r=0;r<89;r++){
    signed char R[89]; for(int j=0;j<89;j++) R[j]=L[(j+r)%89];
    for(int v=0;v<4;v++){
      for(int j=0;j<89;j++){ t[j]=R[j]; t[89+j]=(v&1)?-R[89-1-j]:R[j]; }
      if(v&2){ for(int j=0;j<89;j++) t[89+j]=-t[89+j]; }
      consider(t,"B",r,v);
    }
  }
  fprintf(stderr,"B done bE=%ld\n",bE);
  /* Family C: chirp p=179 sign(sin) equivalent: quadratic residue indicator */
  for(int p=179, dummy=0; dummy<1; dummy++){
    signed char Q[179];
    char*sq=calloc(p,1); for(int x=1;x<p;x++) sq[(long)x*x%p]=1;
    for(int x=0;x<p;x++) Q[x]= sq[x]?1:-1;
    for(int r=0;r<p;r++) for(int d=0;d<p;d++){
      int k=0; for(int j=0;j<p;j++){ int idx=(j+r)%p; if(j!=d) t[k++]=Q[idx]; }
      if(k==n) consider(t,"C",r,d);
    }
    free(sq);
  }
  fprintf(stderr,"C done bE=%ld\n",bE);
  /* Family D: legendre 181, rotate, delete 3 consecutive */
  legendre(181,L);
  for(int r=0;r<181;r++){
    signed char R[181]; for(int j=0;j<181;j++) R[j]=L[(j+r)%181];
    for(int d=0;d<181;d++){
      int k=0; for(int j=0;j<181;j++){ if(((j-d+181)%181)<3) continue; t[k++]=R[j]; }
      if(k!=n) continue;
      consider(t,"D",r,d);
    }
  }
  fprintf(stderr,"D done bE=%ld\n",bE);
  printf("BEST %ld score=%ld\n",bE,15842000000L/bE);
  return 0;
}
