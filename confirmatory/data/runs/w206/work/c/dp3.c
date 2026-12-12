#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NB 47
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

int bd[NB][NB];      /* 0 free, 1 blocked(occupied by fixed piece) */
int Y0,HH,WW,curx;

typedef struct { unsigned key; int val; unsigned prev; unsigned char np; unsigned char ps[8]; } Rec;
Rec *maps[50]; int mapn[50];
typedef struct { unsigned b,c,d; int np; unsigned char ps[8]; } Tr;
Tr *trs; int ntr,cap;
typedef struct { unsigned key; int val; } KV;
KV *buf;

static void push_tr(unsigned b,unsigned c,unsigned d,int np,unsigned char*ps){
  if(ntr>=cap)return;
  trs[ntr].b=b;trs[ntr].c=c;trs[ntr].d=d;trs[ntr].np=np;memcpy(trs[ntr].ps,ps,8);ntr++;
}
void rec(unsigned a,unsigned b,unsigned c,unsigned d,int np,unsigned char*ps){
  int y=-1;
  for(int i=0;i<HH;i++) if(!((a>>i)&1)){y=i;break;}
  if(y<0){ push_tr(b,c,d,np,ps); return; }
  { unsigned na=a|(1u<<y); rec(na,b,c,d,np,ps); }
  for(int o=0;o<nori;o++)for(int k=0;k<7;k++){
    if(ori[o][k][0]!=0)continue;
    int ay=y-ori[o][k][1];
    int ok=1; unsigned nb=b,nc=c,nd=d,na=a;
    for(int i=0;i<7;i++){
      int dx=ori[o][i][0], dy=ay+ori[o][i][1];
      if(dy<0||dy>=HH||curx+dx>=WW){ok=0;break;}
      if(bd[Y0+dy][curx+dx]){ok=0;break;}
      if(dx==0){ if((a>>dy)&1){ok=0;break;} na|=1u<<dy; }
      else if(dx==1){ if((b>>dy)&1){ok=0;break;} nb|=1u<<dy; }
      else if(dx==2){ if((c>>dy)&1){ok=0;break;} nc|=1u<<dy; }
      else { if((d>>dy)&1){ok=0;break;} nd|=1u<<dy; }
    }
    if(!ok)continue;
    ps[np]=(unsigned char)(o*8+ay);
    rec(na,nb,nc,nd,np+1,ps);
  }
}
static int cmpKV(const void*x,const void*y){
  unsigned a=((KV*)x)->key,b=((KV*)y)->key;
  return a<b?-1:(a>b?1:0);
}
/* solve band rows [y0,y0+h) x columns [0,WW) with blocked grid bd. returns max pieces */
int band_solve(int y0,int h,int w){
  Y0=y0;HH=h;WW=w;
  for(int i=0;i<50;i++){ if(maps[i]){free(maps[i]);maps[i]=NULL;} mapn[i]=0;}
  unsigned am=(1u<<h)-1;
  KV *cur0=malloc(sizeof(KV)*cap); KV *nxt0=malloc(sizeof(KV)*cap);
  KV *cur=cur0; KV *nxt=nxt0;
  cur[0].key=0;cur[0].val=0;int nc=1;
  maps[0]=malloc(sizeof(Rec)*1); maps[0][0].key=0;maps[0][0].val=0;maps[0][0].prev=0;maps[0][0].np=0;mapn[0]=1;
  for(int x=0;x<w;x++){
    curx=x;ntr=0;
    unsigned blocka=0;
    for(int i=0;i<h;i++) if(bd[y0+i][x]) blocka|=1u<<i;
    int bn=0;
    for(int i=0;i<nc;i++){
      unsigned key=cur[i].key;int val=cur[i].val;
      unsigned a=(key&am)|blocka,b=(key>>h)&am,c=(key>>(2*h))&am;
      int t0=ntr;
      unsigned char ps[8]={0};
      rec(a,b,c,0,0,ps);
      for(int t=t0;t<ntr;t++){
        unsigned nk=trs[t].b | (trs[t].c<<h) | (trs[t].d<<(2*h));
        buf[bn].key=nk; buf[bn].val=val+trs[t].np; bn++;
      }
    }
    qsort(buf,bn,sizeof(KV),cmpKV);
    int m=0;
    for(int i=0;i<bn;i++){
      if(m>0 && buf[i].key==buf[m-1].key){ if(buf[i].val>buf[m-1].val) buf[m-1].val=buf[i].val; }
      else { buf[m]=buf[i]; m++; }
    }
    maps[x+1]=malloc(sizeof(Rec)*(m>0?m:1)); mapn[x+1]=m;
    for(int i=0;i<m;i++){ maps[x+1][i].key=buf[i].key; maps[x+1][i].val=buf[i].val; }
    memcpy(nxt,buf,sizeof(KV)*m); cur=nxt; nc=m;
    if(!m)return -1;
  }
  int best=-1;
  for(int i=0;i<mapn[w];i++) if(maps[w][i].key==0 && maps[w][i].val>best) best=maps[w][i].val;
  free(cur0); free(nxt0);
  return best;
}
static int lookup(int col,unsigned key){
  int lo=0,hi=mapn[col]-1;
  while(lo<=hi){int mid=(lo+hi)/2; if(maps[col][mid].key==key)return maps[col][mid].val; if(maps[col][mid].key<key)lo=mid+1; else hi=mid-1;}
  return -1000000;
}
/* reconstruct band solution into pcs[]; returns count */
typedef struct { unsigned char o; signed char x,y; } Pc;
Pc band_pcs[200]; int band_np;
int band_reconstruct(int y0,int h,int w){
  Y0=y0;HH=h;WW=w;
  unsigned am=(1u<<h)-1;
  int best=lookup(w,0);
  unsigned tgt_key=0; int tgt_val=best;
  Pc tmp[250]; int nt=0;
  for(int x=w-1;x>=0;x--){
    curx=x;
    unsigned char ps[12]={0};
    int fs=-1,ft=-1;
    unsigned blocka=0;
    for(int i=0;i<h;i++) if(bd[y0+i][x]) blocka|=1u<<i;
    for(int i=0;i<mapn[x];i++){
      unsigned key=maps[x][i].key; int val=maps[x][i].val;
      unsigned a=(key&am)|blocka,b=(key>>h)&am,c=(key>>(2*h))&am;
      ntr=0;
      rec(a,b,c,0,0,ps);
      for(int t=0;t<ntr;t++){
        unsigned nk=trs[t].b | (trs[t].c<<h) | (trs[t].d<<(2*h));
        if(nk==tgt_key && val+trs[t].np==tgt_val){fs=i;ft=t;break;}
      }
      if(ft>=0)break;
    }
    if(ft<0){fprintf(stderr,"recon fail col %d\n",x);return -1;}
    for(int i=0;i<trs[ft].np;i++){
      int code=trs[ft].ps[i]; int o=code/8, ay=code%8;
      Pc p; p.o=(unsigned char)o; p.x=(signed char)x; p.y=(signed char)(y0+ay);
      tmp[nt++]=p;
    }
    tgt_key=maps[x][fs].key; tgt_val=maps[x][fs].val;
  }
  band_np=nt;
  for(int i=0;i<nt;i++) band_pcs[i]=tmp[nt-1-i];
  return nt;
}
void set_piece(int flag,Pc p){
  for(int i=0;i<7;i++) bd[p.y+ori[p.o][i][1]][p.x+ori[p.o][i][0]]=flag;
}
/* global solution */
Pc sol[400]; int nsol=0;
Pc bestsol[400]; int nbest=0;

int main(int argc,char**argv){
  mkori();
  cap=1<<22; trs=malloc(sizeof(Tr)*cap); buf=malloc(sizeof(KV)*cap);
  int seed=argc>1?atoi(argv[1]):1;
  double tlim=argc>2?atof(argv[2]):30.0;
  int BHh=argc>3?atoi(argv[3]):10;
  rs^=(unsigned long long)seed*0x9E3779B97F4A7C15ULL;
  clock_t t0=clock();
  /* sliding band pass */
  memset(bd,0,sizeof(bd)); nsol=0;
  int step=BHh;
  for(int y0=0;y0<NB;y0+=step){
    int h=BHh; if(y0+h>NB)h=NB-y0;
    if(h<1)break;
    int v=band_solve(y0,h,NB);
    if(v<0){fprintf(stderr,"solve failed y0=%d\n",y0);break;}
    band_reconstruct(y0,h,NB);
    for(int i=0;i<band_np;i++){ set_piece(1,band_pcs[i]); sol[nsol++]=band_pcs[i]; }
    fprintf(stderr,"band y0=%d h=%d val=%d total=%d t=%.1f\n",y0,h,v,nsol,(double)(clock()-t0)/CLOCKS_PER_SEC);
    fflush(stderr);
    if(y0+h>=NB)break;
  }
  nbest=nsol; memcpy(bestsol,sol,sizeof(Pc)*nsol);
  FILE*f=fopen("/work/c/best.txt","w");
  for(int i=0;i<nsol;i++){Pc p=sol[i];for(int j=0;j<7;j++)fprintf(f,"%d %d ",p.x+ori[p.o][j][0],p.y+ori[p.o][j][1]);fprintf(f,"\n");}
  fclose(f);
  fprintf(stderr,"initial total %d\n",nsol);
  /* band LNS */
  long long it=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
    it++;
    int h=5+rndi(5); if(h>BHh)h=BHh;
    int y0=rndi(NB-h+1);
    int sy0=y0-3; if(sy0<0)sy0=0;
    int sy1=y0+h+3; if(sy1>NB)sy1=NB;
    int sh=sy1-sy0;
    if(sh>BHh)sh=BHh;  /* limit */
    if(sy0+sh>NB)sy0=NB-sh;
    /* remove pieces intersecting rows [sy0,sy0+sh) */
    Pc keep[400]; int nk=0; int removed=0;
    for(int i=0;i<nsol;i++){
      Pc p=sol[i]; int ymin=99,ymax=-99;
      for(int j=0;j<7;j++){int yy=p.y+ori[p.o][j][1]; if(yy<ymin)ymin=yy; if(yy>ymax)ymax=yy;}
      if(ymax>=sy0 && ymin<sy0+sh){ removed++; } else keep[nk++]=p;
    }
    if(removed==0)continue;
    /* rebuild bd */
    memset(bd,0,sizeof(bd));
    for(int i=0;i<nk;i++) set_piece(1,keep[i]);
    int v=band_solve(sy0,sh,NB);
    if(v<0){ memset(bd,0,sizeof(bd)); for(int i=0;i<nsol;i++) set_piece(1,sol[i]); continue;}
    band_reconstruct(sy0,sh,NB);
    int total=nk+band_np;
    if(total>nsol){
      nsol=0; for(int i=0;i<nk;i++) sol[nsol++]=keep[i];
      for(int i=0;i<band_np;i++) sol[nsol++]=band_pcs[i];
      memset(bd,0,sizeof(bd)); for(int i=0;i<nsol;i++) set_piece(1,sol[i]);
      if(nsol>nbest){ nbest=nsol; memcpy(bestsol,sol,sizeof(Pc)*nsol);
        fprintf(stderr,"it %lld new best %d (t=%.1f)\n",it,nbest,(double)(clock()-t0)/CLOCKS_PER_SEC);
        FILE*g=fopen("/work/c/best.txt","w");
        for(int i=0;i<nsol;i++){Pc p=sol[i];for(int j=0;j<7;j++)fprintf(g,"%d %d ",p.x+ori[p.o][j][0],p.y+ori[p.o][j][1]);fprintf(g,"\n");}
        fclose(g); fflush(stderr);
      }
    } else {
      memset(bd,0,sizeof(bd)); for(int i=0;i<nsol;i++) set_piece(1,sol[i]);
    }
  }
  fprintf(stderr,"final best %d iters %lld\n",nbest,it);
  FILE*g=fopen("/work/c/best.txt","w");
  for(int i=0;i<nbest;i++){Pc p=bestsol[i];for(int j=0;j<7;j++)fprintf(g,"%d %d ",p.x+ori[p.o][j][0],p.y+ori[p.o][j][1]);fprintf(g,"\n");}
  fclose(g);
  return 0;
}
