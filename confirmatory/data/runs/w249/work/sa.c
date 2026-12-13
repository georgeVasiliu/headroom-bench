#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
int N; int L[26][26]; double T;
static int pair_score(int r1,int r2){int sig[26];int*a=L[r1],*b=L[r2];int c,s;
 for(c=0;c<N;c++)sig[a[c]]=b[c];int cnt=0;
 for(s=0;s<N;s++){int t=sig[s];if(t!=s&&sig[t]==s)cnt++;}return cnt/2;}
static int total_score(void){int t=0,a,b;for(a=0;a<N;a++)for(b=a+1;b<N;b++)t+=pair_score(a,b);return t;}
static void readf(const char*fn){FILE*f=fopen(fn,"r");int i,j;for(i=0;i<N;i++)for(j=0;j<N;j++)if(fscanf(f,"%d",&L[i][j])!=1){fprintf(stderr,"bad\n");exit(1);}fclose(f);}
static void writef(const char*fn){FILE*f=fopen(fn,"w");int i,j;for(i=0;i<N;i++){for(j=0;j<N;j++)fprintf(f,"%d%c",L[i][j],j==N-1?'\n':' ');}fclose(f);}
static unsigned long long rs=88172645463325252ULL;
static unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static int rndint(int m){return (int)(rnd()%(unsigned)m);}
static double rndd(void){return (double)(rnd()>>11)*(1.0/9007199254740992.0);}
static int lst[26];
static int oldp(int r1,int r2,int*pi){int k=0,tot=0,b;for(b=0;b<N;b++)if(b!=r1&&b!=r2)lst[k++]=b;*pi=k;
 for(b=0;b<k;b++){tot+=pair_score(r1,lst[b]);tot+=pair_score(r2,lst[b]);}return tot+pair_score(r1,r2);}
static int newp(int r1,int r2,int k){int tot=0,b;for(b=0;b<k;b++){tot+=pair_score(r1,lst[b]);tot+=pair_score(r2,lst[b]);}return tot+pair_score(r1,r2);}
int main(int argc,char**argv){
 N=atoi(argv[1]);readf(argv[2]);
 double secs=atof(argv[3]),T0=atof(argv[4]),T1=atof(argv[5]);
 rs=strtoull(argv[6],0,10)|1;const char*out=argv[7];
 int score=total_score(),best=score,k;long iters=0;
 int sig[26],pos[26],seen[26],mask;
 clock_t t0=clock();
 writef(out);
 while(1){
  iters++;
  if((iters&255)==0){double el=(double)(clock()-t0)/CLOCKS_PER_SEC;if(el>secs)break;}
  double el=(double)(clock()-t0)/CLOCKS_PER_SEC;double fr=el/secs;if(fr>1)fr=1;
  T=T0*pow(T1/T0,fr);
  int mv=rndint(100);
  if(mv<72){
   int r1=rndint(N),r2=rndint(N);if(r1==r2)continue;
   int c;for(c=0;c<N;c++){sig[L[r1][c]]=L[r2][c];pos[L[r1][c]]=c;}
   for(c=0;c<N;c++)seen[c]=0;mask=0;
   for(c=0;c<N;c++)if(!seen[c]){int len=0,x=c;while(!seen[x]){seen[x]=1;x=sig[x];len++;}
    if(len>=3&&(rnd()&1)){x=c;do{mask|=1<<pos[x];x=sig[x];}while(x!=c);}}
   if(!mask)continue;
   int o=oldp(r1,r2,&k);
   for(c=0;c<N;c++)if(mask>>c&1){int t=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=t;}
   int d=newp(r1,r2,k)-o;
   if(d>=0||rndd()<exp(d/T))score+=d;
   else{for(c=0;c<N;c++)if(mask>>c&1){int t=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=t;}}
  } else {
   int c1=rndint(N),c2=rndint(N);if(c1==c2)continue;
   int r;for(r=0;r<N;r++){sig[L[r][c1]]=L[r][c2];pos[L[r][c1]]=r;}
   for(r=0;r<N;r++)seen[r]=0;mask=0;
   for(r=0;r<N;r++)if(!seen[r]){int len=0,x=r;while(!seen[x]){seen[x]=1;x=sig[x];len++;}
    if(len>=3&&(rnd()&1)){x=r;do{mask|=1<<pos[x];x=sig[x];}while(x!=r);}}
   if(!mask)continue;
   int o=score;
   for(r=0;r<N;r++)if(mask>>r&1){int t=L[r][c1];L[r][c1]=L[r][c2];L[r][c2]=t;}
   int nw=total_score(),d=nw-o;
   if(d>=0||rndd()<exp(d/T))score=nw;
   else{for(r=0;r<N;r++)if(mask>>r&1){int t=L[r][c1];L[r][c1]=L[r][c2];L[r][c2]=t;}}
  }
  if(score>best){best=score;writef(out);}
 }
 printf("BEST %d iters %ld\n",best,iters);return 0;}
