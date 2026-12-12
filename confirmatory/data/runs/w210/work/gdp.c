#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
static int Q[4][4][5][5];
static unsigned char L[20][20],bestL[20][20];
static int best;
static unsigned long long st=88172645463325252ULL;
static inline unsigned long long xr(){st^=st<<13;st^=st>>7;st^=st<<17;return st;}
static inline int rnd(int n){return (int)(xr()%(unsigned)n);}
static inline double rd(){return (xr()>>11)*(1.0/9007199254740992.0);}
static void build(){for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int i=0;i<5;i++)for(int k=0;k<5;k++)L[a*5+i][b*5+k]=(a^b)*5+Q[a][b][i][k];}
static int score(){int c=0;for(int r=0;r<20;r++){for(int s=r+1;s<20;s++){for(int x=0;x<20;x++){int v=L[r][x];int y=-1;for(int c2=0;c2<20;c2++)if(L[s][c2]==v){y=c2;break;}if(y>x&&L[r][y]==L[s][x])c++;}}}return c;}
static void save(const char*fn){build();FILE*f=fopen(fn,"w");for(int r=0;r<20;r++){for(int c=0;c<20;c++)fprintf(f,c?" %d":"%d",L[r][c]);fprintf(f,"\n");}fclose(f);}
int main(int argc,char**argv){
  const char*out=argc>1?argv[1]:"gdp.txt";double tl=argc>2?atof(argv[2]):30.0;
  st^=(unsigned long long)(argc>3?atoll(argv[3]):99)*2654435761ULL+7;
  for(int a=0;a<4;a++)for(int b=0;b<4;b++){int s=1+rnd(4),c0=rnd(5);for(int i=0;i<5;i++)for(int k=0;k<5;k++)Q[a][b][i][k]=(i+s*k+c0)%5;}
  int s=score();best=s;build();memcpy(bestL,L,sizeof L);save(out);
  double T=3.0;long it=0;clock_t t0=clock();double lim=tl*CLOCKS_PER_SEC;
  while((double)(clock()-t0)<lim){
    it++;
    int a=rnd(4),b=rnd(4),typ=rnd(3);
    int (*q)[5]=Q[a][b];int saveq[5][5];memcpy(saveq,q,sizeof saveq);
    if(typ==0){int i1=rnd(5),i2=rnd(5);if(i1==i2)continue;for(int k=0;k<5;k++){int t=q[i1][k];q[i1][k]=q[i2][k];q[i2][k]=t;}}
    else if(typ==1){int k1=rnd(5),k2=rnd(5);if(k1==k2)continue;for(int i=0;i<5;i++){int t=q[i][k1];q[i][k1]=q[i][k2];q[i][k2]=t;}}
    else{int c=rnd(5);if(!c)continue;for(int i=0;i<5;i++)for(int k=0;k<5;k++)q[i][k]=(q[i][k]+c)%5;}
    int s2=score();
    if(s2>=s||rd()<exp((s2-s)/T)){s=s2;if(s>best){best=s;build();memcpy(bestL,L,sizeof L);save(out);}}
    else{memcpy(q,saveq,sizeof saveq);}
    T*=0.9999;if(T<0.15)T=0.15;
  }
  fprintf(stderr,"GDP best=%d it=%ld\n",best,it);
  memcpy(L,bestL,sizeof L);save(out);
  return 0;
}
