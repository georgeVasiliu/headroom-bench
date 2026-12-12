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
static void load(const char*p){FILE*f=fopen(p,"r");for(int r=0;r<N;r++)for(int c=0;c<N;c++){int v;if(fscanf(f,"%d",&v)!=1)v=0;L[r][c]=v;}fclose(f);}
static void fixrows(int*rv,int nr){for(int x=0;x<nr;x++)for(int t=0;t<N;t++)if(t!=rv[x])upd(rv[x],t);}
int main(int argc,char**argv){
 rs=atoll(argv[1])*2654435761ULL+12345; if(argc>2&&argv[2][0]!='-') load(argv[2]); else groupD20();
 const char*out=argc>3?argv[3]:"best.txt";
 double TL=argc>4?atof(argv[4]):30.0; int P3=argc>5?atoi(argv[5]):30;
 setinv(); full(); best=I; for(int r=0;r<N;r++)for(int c=0;c<N;c++)BL[r][c]=L[r][c];
 double T=2.0; clock_t st=clock(); long it=0;
 while((double)(clock()-st)/CLOCKS_PER_SEC<TL){
  for(int rep=0;rep<1000;rep++){
   int old=I; int rv[3]; int nr; int cellr[64],cellc[64]; unsigned char cello[64]; int nc=0;
   if((int)(rnd()%100)<P3){
    int r1=rnd()%N,r2=rnd()%N,r3=rnd()%N; if(r1==r2||r1==r3||r2==r3)continue;
    int c1=rnd()%N; int a=L[r1][c1],b=L[r2][c1],c=L[r3][c1];
    if(a==b||a==c||b==c)continue;
    int cols[3],ncol=1; cols[0]=c1;
    for(int cc=0;cc<N&&ncol<3;cc++){ if(cc==c1)continue;
     int x=L[r1][cc],y=L[r2][cc],z=L[r3][cc];
     if((x==a&&y==b&&z==c)||(x==a&&y==c&&z==b)||(x==b&&y==a&&z==c)||(x==b&&y==c&&z==a)||(x==c&&y==a&&z==b)||(x==c&&y==b&&z==a)) cols[ncol++]=cc; }
    if(ncol<3)continue;
    int good=1; int rr[3]; rr[0]=r1;rr[1]=r2;rr[2]=r3;
    for(int x=0;x<3;x++){int s1=0,s2=0,s3=0;for(int y=0;y<3;y++){int v=L[rr[x]][cols[y]];s1+=(v==a);s2+=(v==b);s3+=(v==c);} if(s1!=1||s2!=1||s3!=1)good=0;}
    if(!good)continue;
    for(int y=0;y<3;y++){int cc=cols[y];unsigned char v1=L[r1][cc],v2=L[r2][cc],v3=L[r3][cc];
      L[r1][cc]=v2;L[r2][cc]=v3;L[r3][cc]=v1;inv[r1][v2]=cc;inv[r2][v3]=cc;inv[r3][v1]=cc;
      cellr[nc]=r1;cellc[nc]=cc;cello[nc++]=v1;cellr[nc]=r2;cellc[nc]=cc;cello[nc++]=v2;cellr[nc]=r3;cellc[nc]=cc;cello[nc++]=v3;}
    rv[0]=r1;rv[1]=r2;rv[2]=r3;nr=3;
   } else {
    int r1=rnd()%N,r2=rnd()%N; if(r1==r2)continue;
    int tau[N]; for(int c=0;c<N;c++)tau[c]=inv[r2][L[r1][c]];
    int cyc[N],k=0,s=rnd()%N,c=s; do{cyc[k++]=c;c=tau[c];}while(c!=s);
    for(int t=0;t<k;t++){int cc=cyc[t];unsigned char a=L[r1][cc],b=L[r2][cc];
      L[r1][cc]=b;L[r2][cc]=a;inv[r1][b]=cc;inv[r2][a]=cc;
      cellr[nc]=r1;cellc[nc]=cc;cello[nc++]=a;cellr[nc]=r2;cellc[nc]=cc;cello[nc++]=b;}
    rv[0]=r1;rv[1]=r2;nr=2;
   }
   fixrows(rv,nr);
   int d=I-old, ok=0;
   if(d>=0)ok=1; else if(rndd()<exp((double)d/T))ok=1;
   if(!ok){for(int t=nc-1;t>=0;t--){int r=cellr[t],cc=cellc[t];L[r][cc]=cello[t];} for(int x=0;x<nr;x++){int r=rv[x];for(int c=0;c<N;c++)inv[r][L[r][c]]=c;} fixrows(rv,nr);}
   it++;
   if(I>best){best=I;for(int r=0;r<N;r++)for(int c=0;c<N;c++)BL[r][c]=L[r][c];save(out);}
  }
  T*=0.97;
  if(T<0.3){T=1.8;for(int r=0;r<N;r++)for(int c=0;c<N;c++)L[r][c]=BL[r][c];setinv();full();}
 }
 printf("final %d best %d iters %ld\n",I,best,it);
 save(out); return 0;}
