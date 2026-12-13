#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
int G[16][5][5];
int inv[16][5][5]; // inv[blk][row][val]=col
int N5=0; unsigned char *allSQ; // 161280 x 25
int M5=5,g5[5][5]; int ru5[5], cu5[5][5];
void rec5(int pos){
  if(pos==25){ memcpy(allSQ+N5*25,g5,25); N5++; return;}
  int r=pos/5,c=pos%5;
  for(int v=0;v<5;v++){
    if(ru5[r]>>v&1)continue; if(cu5[c][v])continue;
    ru5[r]|=1<<v; cu5[c][v]=1; g5[r][c]=v; rec5(pos+1);
    ru5[r]&=~(1<<v); cu5[c][v]=0;
  }
}
void rebuild(int b){ for(int i=0;i<5;i++)for(int j=0;j<5;j++) inv[b][i][G[b][i][j]]=j; }
int cntI(int b){ // intercalates inside block
  int c=0;
  for(int r1=0;r1<5;r1++)for(int r2=r1+1;r2<5;r2++)for(int c1=0;c1<5;c1++)for(int c2=c1+1;c2<5;c2++)
    if(G[b][r1][c1]==G[b][r2][c2]&&G[b][r1][c2]==G[b][r2][c1])c++;
  return c;
}
int cntCross(int t,int a,int b){ // a,b in 0..3 encoded as (a1,a2) bits; t nonzero
  int t1=t&1, t2=(t>>1)&1;
  int A=a*4+b, B=((a^t)*4+b), C=(a*4+(b^t)), D=((a^t)*4+(b^t));
  int tot=0;
  for(int i=0;i<5;i++)for(int j=0;j<5;j++){
    int v=G[A][i][j];
    for(int i2=0;i2<5;i2++){
      int j2=inv[D][i2][v];
      if(G[B][i2][j]==G[C][i][j2]) tot++;
    }
  }
  return tot;
}
int total(){
  int s=0; for(int b=0;b<16;b++) s+=cntI(b);
  for(int t=1;t<4;t++)for(int a=0;a<4;a++)for(int b=0;b<4;b++) s+=cntCross(t,a,b)/4;
  return s;
}
unsigned long rngs=12345;
unsigned long rnd(){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs;}
int main(){
  allSQ=malloc(161280*25); rec5(0);
  fprintf(stderr,"N5=%d\n",N5);
  int best=-1; int bestG[16][5][5];
  for(int trial=0;trial<6;trial++){
    for(int b=0;b<16;b++){ int k=rnd()%N5; memcpy(G[b],allSQ+k*25,25); rebuild(b);}
    int cur=total();
    double T=20.0;
    for(long it=0; it<3000000; it++){
      int b=rnd()%16;
      int old[5][5]; memcpy(old,G[b],25); int oldinv[5][5]; memcpy(oldinv,inv[b],25);
      int mv=rnd()%4;
      if(mv==0){int x=rnd()%5,y=rnd()%5; for(int j=0;j<5;j++){int tmp=G[b][x][j];G[b][x][j]=G[b][y][j];G[b][y][j]=tmp;}}
      else if(mv==1){int x=rnd()%5,y=rnd()%5; for(int i=0;i<5;i++){int tmp=G[b][i][x];G[b][i][x]=G[b][i][y];G[b][i][y]=tmp;}}
      else if(mv==2){int x=rnd()%5,y=rnd()%5; for(int i=0;i<5;i++)for(int j=0;j<5;j++){if(G[b][i][j]==x)G[b][i][j]=y; else if(G[b][i][j]==y)G[b][i][j]=x;}}
      else { int k=rnd()%N5; memcpy(G[b],allSQ+k*25,25);}
      rebuild(b);
      int nw=total();
      if(nw>=cur || (rnd()%1000000)< (int)(1000000.0*exp((nw-cur)/T))){
        cur=nw; if(nw>best){best=nw; memcpy(bestG,G,sizeof(G)); fprintf(stderr,"best %d\n",best);}
      } else { memcpy(G[b],old,25); memcpy(inv[b],oldinv,25); }
      T*=0.999995; if(T<0.5)T=0.5;
    }
  }
  printf("BEST %d\n",best);
  // write out the square
  FILE*f=fopen("sq4.txt","w");
  for(int a=0;a<4;a++)for(int i=0;i<5;i++){
    for(int b=0;b<4;b++)for(int j=0;j<5;j++){
      // block symbol F(a,b) = (a1^b1)*2 + (a2^b2)
      int a1=a&1,a2=(a>>1)&1,b1=b&1,b2=(b>>1)&1;
      int fs=((a1^b1)<<1)|(a2^b2);
      printf("%d ",fs*5+bestG[a*4+b][i][j]); fprintf(f,"%d ",fs*5+bestG[a*4+b][i][j]);
    }
    printf("\n"); fprintf(f,"\n");
  }
  fclose(f);
  return 0;
}
