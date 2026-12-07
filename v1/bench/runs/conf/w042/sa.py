import sys, os, subprocess
D = os.path.dirname(os.path.abspath(__file__))
SRC = r'''
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define R 31
#define K 16
#define NT 560
static int M[R][K], B[R][K];
static int cnt[NT][27];
static int tid[K][K][K];
typedef struct {int t,a,b,wa,wb,wc;} E;
static E lst[K][105];
static unsigned long long s[2];
static inline unsigned long long rnd(void){unsigned long long s1=s[0],s0=s[1];s[0]=s0;s1^=s1<<23;s[1]=s1^s0^(s1>>17)^(s0>>26);return s[1]+s0;}
static int fullscore(int A[R][K]){int tot=0;for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++){int seen[27]={0};for(int r=0;r<R;r++){int c=9*A[r][i]+3*A[r][j]+A[r][l];if(!seen[c]){seen[c]=1;tot++;}}}return tot;}
static int readf(const char*p,int A[R][K]){FILE*f=fopen(p,"r");if(!f)return 0;for(int r=0;r<R;r++)for(int c=0;c<K;c++)if(fscanf(f,"%d",&A[r][c])!=1){fclose(f);return 0;}fclose(f);return 1;}
static void writef(const char*p,int A[R][K]){FILE*f=fopen(p,"w");for(int r=0;r<R;r++){for(int c=0;c<K;c++)fprintf(f,c?" %d":"%d",A[r][c]);fprintf(f,"\n");}fclose(f);}
int main(int argc,char**argv){
  double secs=atof(argv[1]);unsigned seed=atoi(argv[2]);double T0=atof(argv[3]),T1=atof(argv[4]);
  const char*sol=argv[5];int startfile=atoi(argv[6]);
  s[0]=seed*2654435761ULL+12345;s[1]=seed*40503ULL+987654321ULL;for(int i=0;i<20;i++)rnd();
  int t=0;for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++)tid[i][j][l]=t++;
  for(int c=0;c<K;c++){int n=0;for(int a=0;a<K;a++)for(int b=a+1;b<K;b++){if(a==c||b==c)continue;E e;e.a=a;e.b=b;
    if(c<a){e.t=tid[c][a][b];e.wc=9;e.wa=3;e.wb=1;}else if(c<b){e.t=tid[a][c][b];e.wa=9;e.wc=3;e.wb=1;}else{e.t=tid[a][b][c];e.wa=9;e.wb=3;e.wc=1;}
    lst[c][n++]=e;}}
  int S[R][K];int filebest=-1;if(readf(sol,S))filebest=fullscore(S);
  if(startfile&&filebest>=0)memcpy(M,S,sizeof(M));else for(int r=0;r<R;r++)for(int c=0;c<K;c++)M[r][c]=rnd()%3;
  memset(cnt,0,sizeof(cnt));int cur=0;
  for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++)for(int r=0;r<R;r++){int c=9*M[r][i]+3*M[r][j]+M[r][l];if(cnt[tid[i][j][l]][c]++==0)cur++;}
  int best=cur;memcpy(B,M,sizeof(M));
  clock_t st=clock();double T=T0;long long it=0;
  double thr[64];
  for(;;){
    if((it&0xFFFF)==0){double el=(double)(clock()-st)/CLOCKS_PER_SEC;if(el>=secs)break;T=T0*pow(T1/T0,el/secs);for(int d=0;d<64;d++)thr[d]=exp(-d/T)*18446744073709551615.0;}
    it++;
    unsigned long long x=rnd();int r=(x>>8)%R,c=(x>>20)%K;int o=M[r][c];int nv=(o+1+((x>>40)&1))%3;
    E*L=lst[c];int d=0;int base[105];
    for(int k=0;k<105;k++){int bs=L[k].wa*M[r][L[k].a]+L[k].wb*M[r][L[k].b];base[k]=bs;int*ct=cnt[L[k].t];d+=(ct[bs+L[k].wc*nv]==0)-(ct[bs+L[k].wc*o]==1);}
    if(d<0){int nd=-d;if(nd>=64)continue;if((double)rnd()>=thr[nd])continue;}
    for(int k=0;k<105;k++){int*ct=cnt[L[k].t];ct[base[k]+L[k].wc*nv]++;ct[base[k]+L[k].wc*o]--;}
    M[r][c]=nv;cur+=d;
    if(cur>best){best=cur;memcpy(B,M,sizeof(M));}
  }
  int chk=fullscore(B);
  printf("iters %lld best %d check %d filebest %d final_cur %d\n",it,best,chk,filebest,cur);
  if(chk>filebest){writef(sol,B);printf("WROTE %d\n",chk);}
  return 0;}
'''
exe = os.path.join(D, 'sa_bin')
if not os.path.exists(exe):
    open(os.path.join(D, 'sa.c'), 'w').write(SRC)
    subprocess.check_call(['gcc', '-O2', '-march=native', '-o', exe, os.path.join(D, 'sa.c'), '-lm'])
a = sys.argv[1:]
subprocess.call([exe, a[0], a[1], a[2], a[3], os.path.join(D, 'solution.txt'), a[4] if len(a) > 4 else '0'])
