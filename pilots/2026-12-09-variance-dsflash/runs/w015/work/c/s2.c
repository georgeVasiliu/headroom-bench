#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
int n,L[24][24],rp[24][24],cp[24][24];
int cnt(){int t=0;for(int a=0;a<n;a++)for(int b=a+1;b<n;b++){int s[24];for(int c=0;c<n;c++)s[L[a][c]]=L[b][c];for(int x=0;x<n;x++){int y=s[x];if(y!=x&&s[y]==x)t++;}}return t/2;}
unsigned long long rs=12345678901234567ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int k){return (int)(xr()%(unsigned)k);}
int mv(int r,int c,int s2){int s1=L[r][c],cr=r,cc=c,k=0;int cl[600][2],nc=0;
 for(;;){cl[nc][0]=cr;cl[nc][1]=cc;nc++;int c2=rp[cr][s2];cl[nc][0]=cr;cl[nc][1]=c2;nc++;int r2=cp[c2][s1];if(r2==r&&c2==c)break;cr=r2;cc=c2;if(++k>n*n)return 0;}
 for(int i=0;i<nc;i++){int rr=cl[i][0],cx=cl[i][1];int sv=(L[rr][cx]==s1)?s2:s1;L[rr][cx]=sv;rp[rr][sv]=cx;cp[cx][sv]=rr;}
 return 1;}
void load(int m){ /* m=0 cyclic,1 D20,2 Z2xZn/2,3 from stdin */
 if(m==0){for(int r=0;r<n;r++)for(int c=0;c<n;c++)L[r][c]=(r+c)%n;}
 else if(m==1){for(int r=0;r<n;r++){int i=r%10,e=r/10;for(int c=0;c<n;c++){int j=c%10,f=c/10;int jj=(e?(10-j)%10:j);L[r][c]=(i+jj)%10+10*(e^f);}}}
 else if(m==2){int mm=n/2;for(int r=0;r<n;r++){int a=r/mm,i=r%mm;for(int c=0;c<n;c++){int b=c/mm,j=c%mm;L[r][c]=(a^b)*mm+(i+j)%mm;}}}
 else {for(int r=0;r<n;r++)for(int c=0;c<n;c++)scanf("%d",&L[r][c]);}
 for(int r=0;r<n;r++)for(int c=0;c<n;c++){rp[r][L[r][c]]=c;cp[c][L[r][c]]=r;}}
int main(int argc,char**argv){n=atoi(argv[1]);int mode=atoi(argv[2]);load(mode);int cur=cnt(),best=cur;
 double T0=atof(argv[3]),T1=atof(argv[4]);long it=atol(argv[5]);
 if(argc>6)rs+=atoll(argv[6]);
 for(long i=0;i<it;i++){if((i&1023)==0){double T=T0*pow(T1/T0,(double)i/it);
   int r=rnd(n),c=rnd(n),s2=rnd(n);if(s2==L[r][c])continue;mv(r,c,s2);int nc2=cnt();int d=nc2-cur;
   if(d>=0||(xr()%1000000)/1e6<exp(d/T)){cur=nc2;if(cur>best){best=cur;}}else mv(r,c,s2);}}
 printf("%d\n",best);fflush(stdout);for(int r=0;r<n;r++){for(int c=0;c<n;c++)printf(c?" %d":"%d",L[r][c]);printf("\n");}return 0;}
