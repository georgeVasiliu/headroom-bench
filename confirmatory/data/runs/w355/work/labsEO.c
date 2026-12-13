#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <math.h>
#include <time.h>

#define MAXN 220
static int n=178;
static short a[MAXN],z[3*MAXN],C[MAXN];
static short bestA[MAXN];
static int bestE;
static const char*bestfile;
static unsigned long long rs;
static inline unsigned rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return (unsigned)(rs>>32);}
static inline double urand(void){return (rnd()+0.5)/4294967296.0;}
static inline double now(void){struct timespec ts;clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}

static void setseq(const short*src){
  memcpy(a,src,n*sizeof(short));
  memset(z,0,sizeof(z));
  for(int i=0;i<n;i++) z[n+i]=a[i];
  for(int k=1;k<n;k++){int s=0;for(int i=0;i+k<n;i++)s+=a[i]*a[i+k];C[k]=(short)s;}
}
static int energy(void){int e=0;for(int k=1;k<n;k++)e+=(int)C[k]*C[k];return e;}
static inline int deltaE(int j){const int aj=a[j];const short*p1=z+n+j+1;const short*p2=z+n+j-1;const short*ck=C+1;
 int s1=0,s2=0;for(int k=1;k<n;k++){int t=(*p1++)+(*p2--);s1+=t*t;s2+=t*(*ck++);}return 4*(s1-aj*s2);}
static inline void applyFlip(int j){const int aj=a[j];const short*p1=z+n+j+1;const short*p2=z+n+j-1;short*ck=C+1;
 for(int k=1;k<n;k++){int t=(*p1++)+(*p2--);*ck=(short)((*ck)-2*aj*t);ck++;}a[j]=(short)-aj;z[n+j]=(short)-aj;}
static int saveBestFrom(const short*s){FILE*f=fopen(bestfile,"w");if(!f)return -1;for(int i=0;i<n;i++)fputc(s[i]>0?'+':'-',f);fputc('\n',f);fclose(f);return 0;}

static long long pk[MAXN];
static int cmp(const void*x,const void*y){long long p=*(const long long*)x,q=*(const long long*)y;return (p>q)-(p<q);}

int main(int argc,char**argv){
  double timelimit=argc>1?atof(argv[1]):10;
  rs=argc>2?strtoull(argv[2],0,10)*2654435761ULL+12345ULL:1; if(rs==0)rs=1;
  bestfile=argc>3?argv[3]:"/work/bEO.txt";
  double tau=argc>4?atof(argv[4]):1.4;
  bestE=INT_MAX;
  {FILE*f=fopen(bestfile,"r");short tmp[MAXN];int cnt=0,ch,ok=1;
   if(f){while((ch=fgetc(f))!=EOF){if(ch=='+'||ch=='-'){if(cnt<n)tmp[cnt++]=(short)(ch=='+'?1:-1);else{ok=0;break;}}}
   fclose(f); if(cnt==n&&ok){setseq(tmp);bestE=energy();memcpy(bestA,tmp,n*sizeof(short));}}}
  double w[MAXN]; double cum[MAXN]; double tot=0;
  for(int r=1;r<=n;r++){w[r-1]=pow((double)r,-tau);tot+=w[r-1];cum[r-1]=tot;}
  for(int r=0;r<n;r++)cum[r]/=tot;

  if(bestE==INT_MAX){ for(int i=0;i<n;i++)a[i]=(short)((rnd()&1)?1:-1); }
  else { memcpy(a,bestA,n*sizeof(short)); }
  setseq(a); int E=energy();
  double t0=now(); long long steps=0;
  long long noimp=0;
  while(now()-t0<timelimit){
    for(int i=0;i<n;i++) pk[i]=(((long long)(deltaE(i)+500000))<<9)|i;
    qsort(pk,n,sizeof(long long),cmp);
    double u=urand(); int r=0; while(r<n-1&&cum[r]<u)r++;
    int j=(int)(pk[n-1-r]&511);
    E+=deltaE(j); applyFlip(j); steps++;
    if(E<bestE){bestE=E;memcpy(bestA,a,n*sizeof(short));saveBestFrom(a);noimp=0;}
    else noimp++;
    if(noimp>300000){ /* diversify: perturb best */
      memcpy(a,bestA,n*sizeof(short)); setseq(a); E=energy();
      for(int t=0;t<3+n/20;t++){int q=(int)(rnd()%(unsigned)n); E+=deltaE(q); applyFlip(q);} 
      noimp=0;
    }
  }
  fprintf(stderr,"EO bestE=%d steps=%lld time=%.2f rate=%.0f/s tau=%.2f\n",bestE,steps,now()-t0,steps/(now()-t0),tau);
  return 0;
}
