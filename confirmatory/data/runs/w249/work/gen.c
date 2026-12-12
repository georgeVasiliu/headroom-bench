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
static void readf(const char*fn){FILE*f=fopen(fn,"r");int i,j;for(i=0;i<N;i++)for(j=0;j<N;j++)if(fscanf(f,"%d",&L[i][j])!=1){fprintf(stderr,"read err\n");exit(1);}fclose(f);}
static void writef(const char*fn){FILE*f=fopen(fn,"w");int i,j;for(i=0;i<N;i++){for(j=0;j<N;j++)fprintf(f,"%d%c",L[i][j],j==N-1?'\n':' ');}fclose(f);}
static unsigned long long rs=88172645463325252ULL;
static unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static int rndint(int m){return (int)(rnd()%(unsigned)m);}
static double rndd(void){return (double)(rnd()>>11)*(1.0/9007199254740992.0);}
static int affected_old(int r1,int r2,int *lst,int*n){int k=0,tot=0,b;for(b=0;b<N;b++)if(b!=r1&&b!=r2){lst[k++]=b;}*n=k;
 for(b=0;b<k;b++){tot+=pair_score(r1,lst[b]);tot+=pair_score(r2,lst[b]);}tot+=pair_score(r1,r2);return tot;}
static int affected_new(int r1,int r2,int *lst,int n){int tot=0,b;for(b=0;b<n;b++){tot+=pair_score(r1,lst[b]);tot+=pair_score(r2,lst[b]);}tot+=pair_score(r1,r2);return tot;}
int main(int argc,char**argv){
 N=atoi(argv[1]); char*mode=argv[2];
 if(!strcmp(mode,"d10")){int a,b,i,j;int rot[10][10],ref[10][10];
  for(i=0;i<10;i++)for(j=0;j<10;j++){rot[i][j]=(i+j)%10;ref[i][j]=(j-i+10)%10;}
  for(a=0;a<20;a++)for(b=0;b<20;b++){int v;
   if(a<10&&b<10)v=rot[a][b];
   else if(a<10)v=10+ref[a][b-10];
   else if(b<10)v=10+rot[a-10][b];
   else v=(b-10-(a-10)+20)%10;
   L[a][b]=v;}
 } else if(!strcmp(mode,"z2z5")){int a,b,c,d;for(a=0;a<4;a++)for(b=0;b<5;b++)for(c=0;c<4;c++)for(d=0;d<5;d++)
   L[a*5+b][c*5+d]=(a^c)*5+((b+d)%5);
 } else if(!strcmp(mode,"dbl")){readf(argv[3]);int i,j,p,q,m=N;static int M[26][26];memcpy(M,L,sizeof M);
   int n2=2*m;for(i=0;i<m;i++)for(p=0;p<2;p++)for(j=0;j<m;j++)for(q=0;q<2;q++)L[i*2+p][j*2+q]=M[i][j]*2+(p^q);N=n2;
 } else if(!strcmp(mode,"count")){readf(argv[3]);printf("SCORE %d\n",total_score());return 0;}
 writef(argv[3]);N=20;printf("SCORE %d\n",total_score());return 0;}
