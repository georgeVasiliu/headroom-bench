#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 20
typedef unsigned long long u64;
static u64 rs=88172645463325252ULL;
static inline u64 xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rn(int n){return (int)(xr()%(u64)n);}
int L[N][N],bestL[N][N];
int cnt(){
 int t=0;
 for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){int p[N];int*A=L[a],*B=L[b];
  for(int c=0;c<N;c++)p[A[c]]=B[c];
  for(int x=0;x<N;x++){int y=p[x];if(y>x&&p[y]==x)t++;}}
 return t;
}
void save(int sc){
 FILE*f=fopen("solution.txt","w");
 for(int r=0;r<N;r++){for(int c=0;c<N;c++)fprintf(f,c?" %d":"%d",L[r][c]);fprintf(f,"\n");}
 fclose(f);printf("saved %d\n",sc);fflush(stdout);
}
static inline int pickmask(int nc){
 int mask,mode=rn(3);
 if(mode==0){mask=1<<rn(nc);}
 else if(mode==1){mask=0;int k=1+rn(3);while(k--)mask|=1<<rn(nc);}
 else {mask=(int)(xr()&((1u<<nc)-1));if(!mask)mask=1<<rn(nc);}
 if(mask==((1<<nc)-1))return 0;
 return mask;
}
void mvrow(){
 int r1=rn(N),r2=rn(N);if(r1==r2)return;
 int phi[N];for(int c=0;c<N;c++)phi[L[r1][c]]=L[r2][c];
 int cid[N];for(int i=0;i<N;i++)cid[i]=-1;int nc=0;
 for(int x=0;x<N;x++)if(cid[x]<0){int y=x;while(cid[y]<0){cid[y]=nc;y=phi[y];}nc++;}
 int mask=pickmask(nc);if(!mask)return;
 for(int c=0;c<N;c++)if((mask>>cid[L[r1][c]])&1){int t=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=t;}
}
void mvcol(){
 int c1=rn(N),c2=rn(N);if(c1==c2)return;
 int psi[N];for(int r=0;r<N;r++)psi[L[r][c1]]=L[r][c2];
 int cid[N];for(int i=0;i<N;i++)cid[i]=-1;int nc=0;
 for(int x=0;x<N;x++)if(cid[x]<0){int y=x;while(cid[y]<0){cid[y]=nc;y=psi[y];}nc++;}
 int mask=pickmask(nc);if(!mask)return;
 for(int r=0;r<N;r++)if((mask>>cid[L[r][c1]])&1){int t=L[r][c1];L[r][c1]=L[r][c2];L[r][c2]=t;}
}
void mvsym(){
 int a=rn(N),b=rn(N);if(a==b)return;
 int ca[N],cb[N],rowB[N];
 for(int r=0;r<N;r++)for(int c=0;c<N;c++){int v=L[r][c];if(v==a)ca[r]=c;else if(v==b)cb[r]=c;}
 for(int r=0;r<N;r++)rowB[cb[r]]=r;
 int pi[N];for(int r=0;r<N;r++)pi[r]=rowB[ca[r]];
 int cid[N];for(int i=0;i<N;i++)cid[i]=-1;int nc=0;
 for(int x=0;x<N;x++)if(cid[x]<0){int y=x;while(cid[y]<0){cid[y]=nc;y=pi[y];}nc++;}
 int mask=pickmask(nc);if(!mask)return;
 for(int r=0;r<N;r++)if((mask>>cid[r])&1){L[r][ca[r]]=b;L[r][cb[r]]=a;}
}
void domv(int t){if(t==0)mvrow();else if(t==1)mvcol();else mvsym();}
int main(int argc,char**argv){
 double TL=argc>1?atof(argv[1]):20.0;
 clock_t st=clock();
 /* D20 */
 {int el[N][2],idx[10][2];
  for(int i=0;i<10;i++)for(int s=0;s<2;s++){idx[i][s]=i*2+s;el[i*2+s][0]=i;el[i*2+s][1]=s;}
  for(int r=0;r<N;r++)for(int c=0;c<N;c++){int i=el[r][0],s=el[r][1],j=el[c][0],t=el[c][1];
   int jj=((s==0)?j:((-j)%10+10)%10);
   L[r][c]=idx[(i+jj)%10][s^t];}}
 int cur=cnt(),bs=cur;memcpy(bestL,L,sizeof L);save(cur);
 double T=3.0;
 long it=0;
 while(1){
  if((it&1023)==0&&((double)(clock()-st)/CLOCKS_PER_SEC)>TL)break;
  int Sv[N][N];memcpy(Sv,L,sizeof L);
  domv(rn(3));
  int nv=cnt();it++;
  if(nv>=cur||(double)(xr()%1000000)/1e6<exp((double)(nv-cur)/T)){
   cur=nv;
   if(cur>bs){bs=cur;memcpy(bestL,L,sizeof L);save(cur);}
  } else memcpy(L,Sv,sizeof L);
  T*=0.999995;
  if(T<0.35){T=3.0;memcpy(L,bestL,sizeof L);cur=bs;
    /* perturb */
    for(int k=0;k<60;k++)domv(rn(3));
    cur=cnt();}
 }
 printf("final best=%d iters=%ld\n",bs,it);
 memcpy(L,bestL,sizeof L);save(bs);
 return 0;
}
