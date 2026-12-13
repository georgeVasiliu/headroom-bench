#include <stdio.h>
#include <stdlib.h>
#include <string.h>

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
int H,W,curx,baseval;
typedef struct { unsigned key; int val; } KV;
typedef struct { unsigned b,c,d; int np; unsigned char ps[8]; } Tr;
Tr *trs; int ntr,cap;
static void push_tr(unsigned b,unsigned c,unsigned d,int np,unsigned char*ps){
  if(ntr>=cap)return;
  trs[ntr].b=b;trs[ntr].c=c;trs[ntr].d=d;trs[ntr].np=np;memcpy(trs[ntr].ps,ps,8);ntr++;
}
void rec(unsigned a,unsigned b,unsigned c,unsigned d,int np,unsigned char*ps){
  int y=-1;
  for(int i=0;i<H;i++) if(!((a>>i)&1)){y=i;break;}
  if(y<0){ push_tr(b,c,d,np,ps); return; }
  { unsigned na=a|(1u<<y); rec(na,b,c,d,np,ps); }
  for(int o=0;o<nori;o++)for(int k=0;k<7;k++){
    if(ori[o][k][0]!=0||ori[o][k][1]!=y)continue;
    int ay=y-ori[o][k][1];
    int ok=1; unsigned nb=b,nc=c,nd=d,na=a;
    for(int i=0;i<7;i++){
      int dx=ori[o][i][0], dy=ay+ori[o][i][1];
      if(dy<0||dy>=H||curx+dx>=W){ok=0;break;}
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
int cmpKV(const void*x,const void*y){
  unsigned a=((KV*)x)->key,b=((KV*)y)->key;
  return a<b?-1:(a>b?1:0);
}
KV *maps[64]; int mapn[64];
int solve_strip(int h,int w){
  H=h;W=w;
  for(int i=0;i<64;i++){maps[i]=NULL;mapn[i]=0;}
  KV *cur=malloc(sizeof(KV)*4); cur[0].key=0;cur[0].val=0;int nc=1;
  KV *nxt=malloc(sizeof(KV)*(1<<22));
  cap=1<<22; if(!trs) trs=malloc(sizeof(Tr)*cap);
  for(int x=0;x<w;x++){
    curx=x;ntr=0;
    for(int i=0;i<nc;i++){
      unsigned key=cur[i].key;int val=cur[i].val;
      unsigned am=(1u<<H)-1;
      unsigned a=key&am,b=(key>>H)&am,c=(key>>(2*H))&am;
      baseval=val; int t0=ntr;
      unsigned char ps[8]={0};
      rec(a,b,c,0,0,ps);
      for(int t=t0;t<ntr;t++) trs[t].np+=0;
      /* store val offset in unused field? do inline: */
      for(int t=t0;t<ntr;t++) trs[t].d|=0;
      /* we'll add val later: use a parallel approach */
      trs[0].np=trs[0].np;
      /* mark */
      for(int t=t0;t<ntr;t++) trs[t].b=trs[t].b; 
      /* simple: write val into a separate array */
      (void)0;
    }
    /* The above is messy; instead do second pass properly below. */
    break;
  }
  return 0;
}
int main(){mkori();printf("nori %d\n",nori);return 0;}
