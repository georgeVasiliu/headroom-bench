#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <time.h>

#define MAXN 220
static int n=178;
static short a[MAXN],z[3*MAXN],C[MAXN];
static short bestA[MAXN];
static int bestE;
static const char*bestfile;
static unsigned long long rs;
static inline unsigned rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return (unsigned)(rs>>32);}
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

static void saveBest(void){FILE*f=fopen(bestfile,"w");if(!f)return;for(int i=0;i<n;i++)fputc(a[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static int saveBestFrom(const short*s){FILE*f=fopen(bestfile,"w");if(!f)return -1;for(int i=0;i<n;i++)fputc(s[i]>0?'+':'-',f);fputc('\n',f);fclose(f);return 0;}

static int tabuUntil[MAXN];
static long long gIter=0;

static int tabuImprove(int E,int maxNoImp,int tenLo,int tenHi){
  int span=tenHi-tenLo+1; int noimp=0;
  for(int j=0;j<n;j++) tabuUntil[j]=-1;
  for(;;){
    gIter++;
    int bestd=INT_MAX,bestj=-1;
    for(int j=0;j<n;j++){
      int d=deltaE(j);
      if(tabuUntil[j]>gIter && E+d>=bestE) continue;
      if(d<bestd||(d==bestd&&(rnd()&1))){bestd=d;bestj=j;}
    }
    if(bestj<0){for(int j=0;j<n;j++){int d=deltaE(j);if(d<bestd){bestd=d;bestj=j;}}}
    applyFlip(bestj); E+=bestd;
    tabuUntil[bestj]=gIter+tenLo+(int)(rnd()%(unsigned)span);
    if(E<bestE){bestE=E;memcpy(bestA,a,n*sizeof(short));saveBestFrom(a);noimp=0;}
    else if(++noimp>maxNoImp) break;
  }
  return E;
}

#define POOL 8
static short pool[POOL][MAXN];
static int poolE[POOL];

int main(int argc,char**argv){
  double timelimit=argc>1?atof(argv[1]):10;
  rs=argc>2?strtoull(argv[2],0,10)*2654435761ULL+12345ULL:1; if(rs==0)rs=1;
  bestfile=argc>3?argv[3]:"/work/b4.txt";
  int tenLo=argc>4?atoi(argv[4]):5, tenHi=argc>5?atoi(argv[5]):12;
  int noImpFac=argc>6?atoi(argv[6]):6;
  int qdiv=argc>7?atoi(argv[7]):6;
  double t0=now();
  bestE=INT_MAX;
  /* load existing best if present */
  {
    FILE*f=fopen(bestfile,"r"); short tmp[MAXN]; int cnt=0,ch,ok=1;
    if(f){ while((ch=fgetc(f))!=EOF){ if(ch=='+'||ch=='-'){ if(cnt<n) tmp[cnt++]=(short)(ch=='+'?1:-1); else {ok=0;break;} } }
      fclose(f); if(cnt==n&&ok){ setseq(tmp); int e=energy(); bestE=e; memcpy(bestA,tmp,n*sizeof(short)); } }
  }
  int maxNoImp=noImpFac*n;
  /* init pool */
  for(int i=0;i<POOL;i++){
    if(i==0 && bestE<INT_MAX){ memcpy(pool[i],bestA,n*sizeof(short)); poolE[i]=bestE; }
    else { for(int j=0;j<n;j++) pool[i][j]=(short)((rnd()&1)?1:-1);
      setseq(pool[i]); poolE[i]=tabuImprove(energy(),maxNoImp,tenLo,tenHi); memcpy(pool[i],a,n*sizeof(short)); }
  }
  long long iters=0;
  while(now()-t0<timelimit){
    int p=(int)(rnd()%(unsigned)POOL);
    setseq(pool[p]);
    int E=poolE[p];
    int q=1+(int)(rnd()%(unsigned)(n/qdiv+1));
    for(int t=0;t<q;t++){ int j=(int)(rnd()%(unsigned)n); E+=deltaE(j); applyFlip(j); }
    E=tabuImprove(E,maxNoImp,tenLo,tenHi);
    /* insert into pool if better than worst */
    int w=0; for(int i=1;i<POOL;i++) if(poolE[i]>poolE[w]) w=i;
    if(E<poolE[w]){ memcpy(pool[w],a,n*sizeof(short)); poolE[w]=E; }
    else if(E<=poolE[w]+8 && (rnd()&3)==0){ memcpy(pool[w],a,n*sizeof(short)); poolE[w]=E; }
    iters++;
  }
  fprintf(stderr,"bestE=%d ils=%lld gIter=%lld time=%.2f\n",bestE,iters,gIter,now()-t0);
  return 0;
}
