#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define N 47
#define MAXP 320

int ori[8][7][2], nori=0;
int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
int cmp2(const void*a,const void*b){int*x=(int*)a,*y=(int*)b;return (x[0]-y[0])*100+(x[1]-y[1]);}
void mkori(){
  int c0[7][2],tmp[7][2];
  for(int i=0;i<7;i++){c0[i][0]=base[i][0];c0[i][1]=base[i][1];}
  for(int r=0;r<4;r++){
    for(int m=0;m<2;m++){
      for(int i=0;i<7;i++){tmp[i][0]= m? -c0[i][0]:c0[i][0]; tmp[i][1]=c0[i][1];}
      int mx=99,my=99;for(int i=0;i<7;i++){if(tmp[i][0]<mx)mx=tmp[i][0];if(tmp[i][1]<my)my=tmp[i][1];}
      int c[7][2];for(int i=0;i<7;i++){c[i][0]=tmp[i][0]-mx;c[i][1]=tmp[i][1]-my;}
      qsort(c,7,sizeof(c[0]),cmp2);
      int dup=0;for(int j=0;j<nori;j++){int same=1;for(int i=0;i<7;i++)if(ori[j][i][0]!=c[i][0]||ori[j][i][1]!=c[i][1]){same=0;break;}if(same){dup=1;break;}}
      if(!dup){for(int i=0;i<7;i++){ori[nori][i][0]=c[i][0];ori[nori][i][1]=c[i][1];}nori++;}
    }
    int n2[7][2]; for(int i=0;i<7;i++){n2[i][0]=c0[i][1];n2[i][1]=-c0[i][0];}
    int mx=99,my=99;for(int i=0;i<7;i++){if(n2[i][0]<mx)mx=n2[i][0];if(n2[i][1]<my)my=n2[i][1];}
    for(int i=0;i<7;i++){c0[i][0]=n2[i][0]-mx;c0[i][1]=n2[i][1]-my;}
  }
}
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned long long)n); }

typedef struct { unsigned char o; signed char x,y; } Pc;
short bd[N][N];
unsigned char freec[N][N];
unsigned char dead[N][N];
int cnt[N][N];
Pc pc[MAXP]; int np=0;
Pc bpc[MAXP]; int bnp=0;

/* count valid placements covering (x,y), respecting freec if restricted */
static int count_cell(int x,int y,int restricted){
  int c=0;
  for(int o=0;o<nori;o++)for(int k=0;k<7;k++){
    int ax=x-ori[o][k][0], ay=y-ori[o][k][1];
    int ok=1;
    for(int i=0;i<7;i++){
      int xx=ax+ori[o][i][0], yy=ay+ori[o][i][1];
      if(xx<0||xx>=N||yy<0||yy>=N||bd[yy][xx]!=-1||(restricted&&!freec[yy][xx])){ok=0;break;}
    }
    if(ok)c++;
  }
  return c;
}
static inline int inregion(int x,int y,int restricted){ return !restricted || freec[y][x]; }

static void place_piece(unsigned char o,int x,int y,int restricted){
  for(int i=0;i<7;i++) bd[y+ori[o][i][1]][x+ori[o][i][0]]=np;
  Pc p; p.o=o;p.x=(signed char)x;p.y=(signed char)y; pc[np++]=p;
  /* update counts in expanded bbox */
  int x0=99,x1=-99,y0=99,y1=-99;
  for(int i=0;i<7;i++){int xx=x+ori[o][i][0],yy=y+ori[o][i][1];
    if(xx<x0)x0=xx; if(xx>x1)x1=xx; if(yy<y0)y0=yy; if(yy>y1)y1=yy;}
  if(x0<3)x0=3; if(y0<3)y0=3; if(x1>N-4)x1=N-4; if(y1>N-4)y1=N-4;
  for(int yy=y0-3;yy<=y1+3;yy++)for(int xx=x0-3;xx<=x1+3;xx++){
    if(xx<0||xx>=N||yy<0||yy>=N)continue;
    if(bd[yy][xx]!=-1)continue;
    if(!inregion(xx,yy,restricted))continue;
    cnt[yy][xx]=count_cell(xx,yy,restricted);
  }
}
/* min-count greedy over region. returns np */
static int fill_region(int restricted,int rndmode){
  /* init counts */
  for(int y=0;y<N;y++)for(int x=0;x<N;x++){
    dead[y][x]=0;
    if(bd[y][x]!=-1||!inregion(x,y,restricted)){cnt[y][x]=0;dead[y][x]=1;continue;}
    cnt[y][x]=count_cell(x,y,restricted);
  }
  for(;;){
    int best=100000,bx=-1,by=-1,nb=0;
    for(int y=0;y<N;y++)for(int x=0;x<N;x++){
      if(dead[y][x])continue;
      int c=cnt[y][x];
      if(c<best){best=c;bx=x;by=y;nb=1;}
      else if(c==best && rndmode && rndi(++nb)==0){bx=x;by=y;}
    }
    if(bx<0)break;
    if(best==0){dead[by][bx]=1;continue;}
    /* pick random placement covering (bx,by) */
    int axs[64],ays[64],os[64],m=0;
    for(int o=0;o<nori;o++)for(int k=0;k<7;k++){
      int ax=bx-ori[o][k][0], ay=by-ori[o][k][1];
      int ok=1;
      for(int i=0;i<7;i++){int xx=ax+ori[o][i][0],yy=ay+ori[o][i][1];
        if(xx<0||xx>=N||yy<0||yy>=N||bd[yy][xx]!=-1||(restricted&&!freec[yy][xx])){ok=0;break;}}
      if(ok){axs[m]=ax;ays[m]=ay;os[m]=o;m++;}
    }
    if(m==0){dead[by][bx]=1;continue;}
    int s=rndmode?rndi(m):0;
    place_piece((unsigned char)os[s],axs[s],ays[s],restricted);
  }
  return np;
}
int main(int argc,char**argv){
  mkori();
  long long iters = argc>1? atoll(argv[1]) : 20000;
  int seed = argc>2? atoi(argv[2]) : 1;
  rs ^= (unsigned long long)seed*0x9E3779B97F4A7C15ULL;
  int bestn=0;
  memset(freec,1,sizeof(freec));
  for(int r=0;r<20;r++){
    memset(bd,-1,sizeof(bd)); np=0;
    int n=fill_region(0,1);
    if(n>bestn){bestn=n;bnp=np;memcpy(bpc,pc,sizeof(Pc)*np);}
  }
  fprintf(stderr,"init %d\n",bestn);
  Pc savepc[MAXP]; short savebd[N][N]; int savenp;
  for(long long it=0;it<iters;it++){
    memcpy(savepc,pc,sizeof(Pc)*np); savenp=np; memcpy(savebd,bd,sizeof(bd));
    int w=5+rndi(10), h=5+rndi(10);
    int wx=rndi(N-w+1), wy=rndi(N-h+1);
    memset(freec,0,sizeof(freec));
    int touched[MAXP]; int nt=0;
    for(int y=wy;y<wy+h;y++)for(int x=wx;x<wx+w;x++){
      freec[y][x]=1; short p=bd[y][x];
      if(p>=0){int seen=0;for(int t=0;t<nt;t++)if(touched[t]==p){seen=1;break;} if(!seen)touched[nt++]=p;}
    }
    if(!nt)continue;
    for(int t=0;t<nt;t++){Pc p=pc[touched[t]];for(int i=0;i<7;i++){int xx=p.x+ori[p.o][i][0],yy=p.y+ori[p.o][i][1];bd[yy][xx]=-1;freec[yy][xx]=1;}}
    int newnp=0;Pc tmp[MAXP];
    for(int i=0;i<np;i++){int d=0;for(int t=0;t<nt;t++)if(touched[t]==i){d=1;break;} if(!d)tmp[newnp++]=pc[i];}
    memcpy(pc,tmp,sizeof(Pc)*newnp);
    np=newnp;
    for(int i=0;i<np;i++){Pc p=pc[i];for(int j=0;j<7;j++)bd[p.y+ori[p.o][j][1]][p.x+ori[p.o][j][0]]=i;}
    fill_region(1,1);
    if(np>bestn){bestn=np;bnp=np;memcpy(bpc,pc,sizeof(Pc)*np);
      fprintf(stderr,"it %lld best %d np %d savenp %d\n",it,bestn,np,savenp);
      FILE*f=fopen("/work/c/best.txt","w");
      for(int i=0;i<bnp;i++){Pc p=bpc[i];for(int j=0;j<7;j++)fprintf(f,"%d %d ",p.x+ori[p.o][j][0],p.y+ori[p.o][j][1]);fprintf(f,"\n");}
      fclose(f);
    }
    if(np<savenp){np=savenp;memcpy(pc,savepc,sizeof(Pc)*np);memcpy(bd,savebd,sizeof(bd));}
  }
  fprintf(stderr,"final %d\n",bestn);
  return 0;
}
