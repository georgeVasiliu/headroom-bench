#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define OFF 256
#define MAXN 200
static int n=178;
static signed char ap[OFF+MAXN+OFF];
#define A(i) ap[(OFF)+(i)]
static int C[MAXN];
static long E;
static unsigned long long st=88172645463325252ULL;
static inline unsigned long long rnd64(void){ st^=st<<13; st^=st>>7; st^=st<<17; return st; }
static inline void apply(int j){
  int J=OFF+j; int aj=ap[J]; ap[J]=-aj;
  for(int k=1;k<n;k++){
    int s=aj*(ap[J+k]+ap[J-k]);
    E += 4*(long)s*((long)s-C[k]);
    C[k] -= 2*s;
  }
}
static void computeE(void){
  E=0;
  for(int k=1;k<n;k++){ int c=0; for(int i=0;i+k<n;i++) c+=A(i)*A(i+k); C[k]=c; E+=(long)c*c; }
}
static void save(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<n;i++) fputc(A(i)>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static long bestE; static signed char besta[MAXN];
static inline long dEj(int j){
  int J=OFF+j; int aj=ap[J]; long S1=0,S2=0;
  for(int k=1;k<n;k++){ int u=ap[J+k]+ap[J-k]; S1+=(long)u*u; S2+=(long)C[k]*u; }
  return 4*S1-4*(long)aj*S2;
}
static void descend(void){
  for(;;){ long bd=0; int bj=-1;
    for(int j=0;j<n;j++){ long d=dEj(j); if(d<bd){bd=d;bj=j;} }
    if(bj<0) break; apply(bj); }
}
int main(int argc,char**argv){
  double tlim=argc>1?atof(argv[1]):60.0;
  int W=argc>2?atoi(argv[2]):20;
  if(argc>3) st=(unsigned long long)strtoull(argv[3],0,10)*2654435761ULL+12345ULL;
  if(!st) st=1;
  const char*out=argc>4?argv[4]:"/work/l2.txt";
  memset(ap,0,sizeof(ap));
  FILE*fi=(argc>5&&argv[5][0]!='-')?fopen(argv[5],"r"):NULL;
  if(fi){ int i=0,ch; while((ch=fgetc(fi))!=EOF&&i<n){ if(ch=='+')A(i++)=1; else if(ch=='-')A(i++)=-1; } fclose(fi); }
  else for(int i=0;i<n;i++) A(i)=(rnd64()&1)?1:-1;
  computeE(); bestE=E; for(int i=0;i<n;i++) besta[i]=A(i); save(out);
  descend();
  if(E<bestE){bestE=E;for(int i=0;i<n;i++)besta[i]=A(i);save(out);}
  fprintf(stderr,"start E=%ld\n",E);
  clock_t t0=clock(); unsigned lim=1u<<W; long wins=0; int pos[40];
  double lastp=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tlim) break;
    if(el-lastp>5.0){ lastp=el; fprintf(stderr," t=%.0f wins=%ld best=%ld E=%ld\n",el,wins,bestE,E); }
    wins++;
    if(wins&1){
      int s=(int)(rnd64()%(unsigned)(n-W+1));
      for(int b=0;b<W;b++) pos[b]=s+b;
    } else {
      char used[MAXN]; memset(used,0,n);
      int c=0;
      while(c<W){ int p=(int)(rnd64()%n); if(!used[p]){used[p]=1;pos[c++]=p;} }
    }
    long bl=E; unsigned bmask=0;
    for(unsigned i=1;i<lim;i++){ apply(pos[__builtin_ctz(i)]); if(E<bl){bl=E;bmask=i^(i>>1);} }
    unsigned cur=(lim-1)^((lim-1)>>1);
    for(int b=0;b<W;b++) if(cur>>b&1) apply(pos[b]);
    for(int b=0;b<W;b++) if(bmask>>b&1) apply(pos[b]);
    computeE(); descend();
    if(E<bestE){bestE=E;for(int i=0;i<n;i++)besta[i]=A(i);save(out);
      fprintf(stderr,"  improved E=%ld at t=%.1f wins=%ld\n",E,(double)(clock()-t0)/CLOCKS_PER_SEC,wins);}
  }
  for(int i=0;i<n;i++) A(i)=besta[i]; computeE();
  fprintf(stderr,"FINAL W=%d bestE=%ld score=%ld wins=%ld\n",W,bestE,15842000000L/bestE,wins);
  return 0;
}
