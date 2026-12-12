#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <time.h>
#define MAXN 220
static int n=178;
static short a[MAXN],z[3*MAXN],C[MAXN],bestA[MAXN];
static int bestE; static const char*bestfile;
static unsigned long long rs;
static inline unsigned rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return (unsigned)(rs>>32);}
static inline double now(void){struct timespec ts;clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
static void rebuild(void){memset(z,0,sizeof(z));for(int i=0;i<n;i++)z[n+i]=a[i];
 for(int k=1;k<n;k++){int s=0;for(int i=0;i+k<n;i++)s+=a[i]*a[i+k];C[k]=(short)s;}}
static int energy(void){int e=0;for(int k=1;k<n;k++)e+=(int)C[k]*C[k];return e;}
static inline int deltaE(int j){const int aj=a[j];const short*p1=z+n+j+1;const short*p2=z+n+j-1;const short*ck=C+1;
 int s1=0,s2=0;for(int k=1;k<n;k++){int t=(*p1++)+(*p2--);s1+=t*t;s2+=t*(*ck++);}return 4*(s1-aj*s2);}
static inline void applyFlip(int j){const int aj=a[j];const short*p1=z+n+j+1;const short*p2=z+n+j-1;short*ck=C+1;
 for(int k=1;k<n;k++){int t=(*p1++)+(*p2--);*ck=(short)((*ck)-2*aj*t);ck++;}a[j]=(short)-aj;z[n+j]=(short)-aj;}
static void saveBest(void){FILE*f=fopen(bestfile,"w");if(!f)return;for(int i=0;i<n;i++)fputc(a[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static int tabuUntil[MAXN];
int main(int argc,char**argv){
 double timelimit=argc>1?atof(argv[1]):10; rs=argc>2?strtoull(argv[2],0,10)*2654435761ULL+12345ULL:1;
 bestfile=argc>3?argv[3]:"/work/b3.txt"; int tenLo=argc>4?atoi(argv[4]):5,tenHi=argc>5?atoi(argv[5]):12;
 int maxNoImp=argc>6?atoi(argv[6]):100000;
 if(rs==0)rs=1; bestE=INT_MAX; double t0=now(); int span=tenHi-tenLo+1;
 for(int i=0;i<n;i++)a[i]=(short)((rnd()&1)?1:-1); a[0]=1;
 rebuild(); int E=energy(); for(int i=0;i<n;i++)tabuUntil[i]=0; int noimp=0;
 long long iter=0; double nexttr=0;
 for(;;iter++){
  int bestd=INT_MAX,bestj=-1;
  for(int j=0;j<n;j++){int d=deltaE(j);
   if(tabuUntil[j]>iter&&E+d>=bestE)continue;
   if(d<bestd||(d==bestd&&(rnd()&1))){bestd=d;bestj=j;}}
  if(bestj<0){for(int j=0;j<n;j++){int d=deltaE(j);if(d<bestd){bestd=d;bestj=j;}}}
  applyFlip(bestj); E+=bestd; tabuUntil[bestj]=iter+tenLo+(int)(rnd()%(unsigned)span);
  if(E<bestE){bestE=E;memcpy(bestA,a,n*sizeof(short));saveBest();noimp=0;}
  else if(++noimp>maxNoImp){fprintf(stderr,"stuck E=%d\n",E);break;}
  if((iter&65535)==0){double t=now()-t0; if(t>=timelimit){fprintf(stderr,"TIMELIMIT\n");break;}
    if(t>=nexttr){nexttr=t+2;fprintf(stderr,"t=%.1f bestE=%d curE=%d\n",t,bestE,E);}}
 }
 fprintf(stderr,"final bestE=%d iter=%lld time=%.2f rate=%.0f\n",bestE,iter,now()-t0,iter/(now()-t0));
 return 0;}
