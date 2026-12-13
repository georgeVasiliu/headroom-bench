#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define N 47
#define MAXP 320

int ori[8][7][2], nori=0;
int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
int cmp2(const void*a,const void*b){int*x=(int*)a,*y=(int*)b;return (x[0]-y[0])*100+(x[1]-y[1]);}
void mkori(){
  int cur0[7][2],tmp[7][2];
  for(int i=0;i<7;i++){cur0[i][0]=base[i][0];cur0[i][1]=base[i][1];}
  for(int r=0;r<4;r++){
    for(int m=0;m<2;m++){
      for(int i=0;i<7;i++){tmp[i][0]= m? -cur0[i][0]:cur0[i][0]; tmp[i][1]=cur0[i][1];}
      int mx=99,my=99;for(int i=0;i<7;i++){if(tmp[i][0]<mx)mx=tmp[i][0];if(tmp[i][1]<my)my=tmp[i][1];}
      int c[7][2];for(int i=0;i<7;i++){c[i][0]=tmp[i][0]-mx;c[i][1]=tmp[i][1]-my;}
      qsort(c,7,sizeof(c[0]),cmp2);
      int dup=0;for(int j=0;j<nori;j++){int same=1;for(int i=0;i<7;i++)if(ori[j][i][0]!=c[i][0]||ori[j][i][1]!=c[i][1]){same=0;break;}if(same){dup=1;break;}}
      if(!dup){for(int i=0;i<7;i++){ori[nori][i][0]=c[i][0];ori[nori][i][1]=c[i][1];}nori++;}
    }
    int n2[7][2]; for(int i=0;i<7;i++){n2[i][0]=cur0[i][1];n2[i][1]=-cur0[i][0];}
    int mx=99,my=99;for(int i=0;i<7;i++){if(n2[i][0]<mx)mx=n2[i][0];if(n2[i][1]<my)my=n2[i][1];}
    for(int i=0;i<7;i++){cur0[i][0]=n2[i][0]-mx;cur0[i][1]=n2[i][1]-my;}
  }
}

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()% (unsigned long long)n); }

typedef struct { unsigned char o; signed char x,y; } Pc;

short bd[N][N];   /* -1 empty, else piece idx */
unsigned char freec[N][N];
Pc pc[MAXP]; int np=0;

/* best solution */
Pc bpc[MAXP]; int bnp=0;

static inline void place(Pc p){
  for(int i=0;i<7;i++) bd[p.y+ori[p.o][i][1]][p.x+ori[p.o][i][0]]=np;
  pc[np++]=p;
}
static inline void unplace_last(){
  np--; Pc p=pc[np];
  for(int i=0;i<7;i++) bd[p.y+ori[p.o][i][1]][p.x+ori[p.o][i][0]]=-1;
}

/* try to place a piece covering cell (x,y). restricted mode: require freec */
static int try_cell(int x,int y,int restricted,int rndmode){
  int o0=rndi(8), k0=rndi(7);
  int cnt=0; int cx[64],cy[64],co[64];
  for(int t=0;t<8;t++){
    int o=(o0+t)&7;
    for(int k=0;k<7;k++){
      int kk=(k0+k)%7;
      int ax=x-ori[o][kk][0], ay=y-ori[o][kk][1];
      int ok=1;
      for(int i=0;i<7;i++){
        int xx=ax+ori[o][i][0], yy=ay+ori[o][i][1];
        if(xx<0||xx>=N||yy<0||yy>=N||bd[yy][xx]!=-1||(restricted&&!freec[yy][xx])){ok=0;break;}
      }
      if(ok){ cx[cnt]=ax;cy[cnt]=ay;co[cnt]=o;cnt++;
        if(cnt>=64)goto done; }
    }
  }
done:
  if(!cnt)return 0;
  int s = rndmode? rndi(cnt) : 0;
  Pc p; p.o=(unsigned char)co[s]; p.x=(signed char)cx[s]; p.y=(signed char)cy[s];
  place(p);
  return 1;
}

int cellorder[N*N];
void shuffle_cells(int *a,int n){ for(int i=n-1;i>0;i--){int j=rndi(i+1);int t=a[i];a[i]=a[j];a[j]=t;} }

int greedy_all(){
  np=0; memset(bd,-1,sizeof(bd));
  for(int i=0;i<N*N;i++)cellorder[i]=i;
  shuffle_cells(cellorder,N*N);
  for(int i=0;i<N*N;i++){
    int c=cellorder[i], x=c%N, y=c/N;
    if(bd[y][x]!=-1)continue;
    try_cell(x,y,0,1);
  }
  return np;
}

/* LNS */
int main(int argc,char**argv){
  mkori();
  long long iters = argc>1? atoll(argv[1]) : 200000;
  int seed = argc>2? atoi(argv[2]) : 1;
  rs ^= (unsigned long long)seed*0x9E3779B97F4A7C15ULL;
  int bestn=0;
  /* initial: several greedy runs */
  for(int r=0;r<50;r++){
    int n=greedy_all();
    if(n>bestn){ bestn=n; bnp=np; memcpy(bpc,pc,sizeof(Pc)*np); }
  }
  fprintf(stderr,"initial best %d\n",bestn);
  /* LNS */
  Pc savepc[MAXP]; short savebd[N][N]; int savenp;
  for(long long it=0; it<iters; it++){
    /* snapshot */
    memcpy(savepc,pc,sizeof(Pc)*np); savenp=np; memcpy(savebd,bd,sizeof(bd));
    int w=6+rndi(9), h=6+rndi(9);
    int wx=rndi(N-w+1), wy=rndi(N-h+1);
    /* free set */
    memset(freec,0,sizeof(freec));
    int touched[MAXP]; int nt=0;
    for(int y=wy;y<wy+h;y++)for(int x=wx;x<wx+w;x++){
      freec[y][x]=1;
      short p=bd[y][x];
      if(p>=0){ int seen=0; for(int t=0;t<nt;t++)if(touched[t]==p){seen=1;break;} if(!seen)touched[nt++]=p; }
    }
    if(nt==0)continue;
    /* remove those pieces (mark all their cells free), remove from list by rebuilding */
    for(int t=0;t<nt;t++){ Pc p=pc[touched[t]]; for(int i=0;i<7;i++){int xx=p.x+ori[p.o][i][0],yy=p.y+ori[p.o][i][1]; bd[yy][xx]=-1; freec[yy][xx]=1;} }
    /* compact piece list */
    int newnp=0; Pc tmp[MAXP];
    for(int i=0;i<np;i++){
      int dead=0; for(int t=0;t<nt;t++)if(touched[t]==i){dead=1;break;}
      if(!dead) tmp[newnp++]=pc[i];
    }
    np=0; memcpy(pc,tmp,sizeof(Pc)*newnp);
    for(int i=0;i<newnp;i++){ Pc p=pc[i]; for(int j=0;j<7;j++) bd[p.y+ori[p.o][j][1]][p.x+ori[p.o][j][0]]=i; }
    np=newnp;
    /* collect free cells, shuffle, fill */
    int fl[N*N], nf=0;
    for(int y=0;y<N;y++)for(int x=0;x<N;x++) if(freec[y][x]&&bd[y][x]==-1) fl[nf++]=y*N+x;
    shuffle_cells(fl,nf);
    for(int i=0;i<nf;i++){int c=fl[i],x=c%N,y=c/N; if(bd[y][x]==-1) try_cell(x,y,1,1);}
    if(np>bestn){ bestn=np; bnp=np; memcpy(bpc,pc,sizeof(Pc)*np);
       fprintf(stderr,"it %lld best %d\n",it,bestn);
       /* write out */
       FILE*f=fopen("/work/c/best.txt","w");
       for(int i=0;i<bnp;i++){Pc p=bpc[i]; for(int j=0;j<7;j++)fprintf(f,"%d %d ",p.x+ori[p.o][j][0],p.y+ori[p.o][j][1]); fprintf(f,"\n");}
       fclose(f);
    }
    if(np<savenp){ /* revert */ np=savenp; memcpy(pc,savepc,sizeof(Pc)*np); memcpy(bd,savebd,sizeof(bd)); }
  }
  fprintf(stderr,"final best %d\n",bestn);
  return 0;
}
