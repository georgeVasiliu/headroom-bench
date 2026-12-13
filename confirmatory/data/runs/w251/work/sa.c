#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#define N 20
static unsigned char L[N][N],BL[N][N]; static int inv[N][N],C[N][N],I,best;
static unsigned long long rs;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rndd(){return (double)(rnd()>>11)*(1.0/9007199254740992.0);}
static void setinv(){for(int r=0;r<N;r++)for(int c=0;c<N;c++)inv[r][L[r][c]]=c;}
static int pc(int i,int j){int tau[N],t=0;for(int c=0;c<N;c++)tau[c]=inv[j][L[i][c]];for(int c=0;c<N;c++)if(tau[c]>c&&tau[tau[c]]==c)t++;return t;}
static void full(){I=0;for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){C[i][j]=pc(i,j);I+=C[i][j];}}
static void upd(int i,int j){if(i>j){int t=i;i=j;j=t;}int v=pc(i,j);I+=v-C[i][j];C[i][j]=v;}
static void save(const char*p){FILE*f=fopen(p,"w");for(int r=0;r<N;r++){for(int c=0;c<N;c++)fprintf(f,c?" %d":"%d",L[r][c]);fprintf(f,"\n");}fclose(f);}
static void groupD20(){for(int i=0;i<N;i++)for(int j=0;j<N;j++){int v;
 if(i<10){v= j<10? (i+j)%10 : 10+((j-10-i)%10+10)%10;}else{v= j<10? 10+((i-10+j)%10+10)%10 : ((j-10-(i-10))%10+10)%10;}
 L[i][j]=v;}}
static void groupD10Z2(){for(int i=0;i<N;i++)for(int j=0;j<N;j++){int e1=i/10,d1=i%10,e2=j/10,d2=j%10,v;
 if(d1<5){v= d2<5? (d1+d2)%5 : 5+(d2-5-d1)%5;}else{v= d2<5? 5+(d1-5+d2)%5 : ((d2-5-(d1-5))%5+5)%5;}
 L[i][j]=((e1+e2)%2)*10+v;}}
static void load(const char*p){FILE*f=fopen(p,"r");for(int r=0;r<N;r++)for(int c=0;c<N;c++){int v;if(fscanf(f,"%d",&v)!=1)v=0;L[r][c]=v;}fclose(f);}
int main(int argc,char**argv){
 rs=atoll(argv[1])*2654435761ULL+12345; if(argc>2&&argv[2][0]!='-') load(argv[2]); else {groupD20();}
 const char*out=argc>3?argv[3]:"best.txt";
 double TL=argc>4?atof(argv[4]):30.0;
 setinv(); full(); best=I; for(int r=0;r<N;r++)for(int c=0;c<N;c++)BL[r][c]=L[r][c];
 double T=2.0; clock_t st=clock(); long it=0,lastimp=0;
 while((double)(clock()-st)/CLOCKS_PER_SEC<TL){
  for(int rep=0;rep<1000;rep++){
   int r1=rnd()%N,r2=rnd()%N; if(r1==r2)continue;
   int tau[N]; for(int c=0;c<N;c++)tau[c]=inv[r2][L[r1][c]];
   int cyc[N],k=0,s=rnd()%N,c=s; do{cyc[k++]=c;c=tau[c];}while(c!=s);
   int old=I;
   for(int t=0;t<k;t++){int cc=cyc[t];unsigned char a=L[r1][cc],b=L[r2][cc];L[r1][cc]=b;L[r2][cc]=a;inv[r1][b]=cc;inv[r2][a]=cc;}
   for(int t=0;t<N;t++){if(t!=r1)upd(r1,t);if(t!=r2&&t!=r1)upd(r2,t);}
   int d=I-old; int ok=0;
   if(d>=0)ok=1; else if(rndd()<exp((double)d/T))ok=1;
   if(!ok){for(int t=0;t<k;t++){int cc=cyc[t];unsigned char a=L[r1][cc],b=L[r2][cc];L[r1][cc]=b;L[r2][cc]=a;inv[r1][b]=cc;inv[r2][a]=cc;}
    for(int t=0;t<N;t++){if(t!=r1)upd(r1,t);if(t!=r2&&t!=r1)upd(r2,t);} }
   it++;
   if(I>best){best=I;for(int r=0;r<N;r++)for(int c=0;c<N;c++)BL[r][c]=L[r][c];save(out);lastimp=it;}
  }
  T*=0.97;
  if(T<0.3){T=1.8;for(int r=0;r<N;r++)for(int c=0;c<N;c++)L[r][c]=BL[r][c];setinv();full();}
 }
 printf("final %d best %d iters %ld\n",I,best,it);
 save(out);
 return 0;}
