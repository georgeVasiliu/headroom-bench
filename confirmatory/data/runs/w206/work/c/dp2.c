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

int H,W,curx;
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
    if(ori[o][k][0]!=0)continue;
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
static int cmpKV(const void*x,const void*y){
  unsigned a=((KV*)x)->key,b=((KV*)y)->key;
  return a<b?-1:(a>b?1:0);
}
KV *maps[80]; int mapn[80];
KV *buf;

int solve_strip(int h,int w,int verbose){
  H=h;W=w;
  for(int i=0;i<80;i++){maps[i]=NULL;mapn[i]=0;}
  KV *cur=malloc(sizeof(KV)*4); cur[0].key=0;cur[0].val=0;int nc=1;
  maps[0]=malloc(sizeof(KV)); maps[0][0].key=0;maps[0][0].val=0;mapn[0]=1;
  for(int x=0;x<w;x++){
    curx=x;ntr=0;
    int bn=0;
    unsigned am=(1u<<H)-1;
    for(int i=0;i<nc;i++){
      unsigned key=cur[i].key;int val=cur[i].val;
      unsigned a=key&am,b=(key>>H)&am,c=(key>>(2*H))&am;
      int t0=ntr;
      unsigned char ps[8]={0};
      rec(a,b,c,0,0,ps);
      for(int t=t0;t<ntr;t++){
        unsigned nk=trs[t].b | (trs[t].c<<H) | (trs[t].d<<(2*H));
        buf[bn].key=nk; buf[bn].val=val+trs[t].np; bn++;
      }
    }
    qsort(buf,bn,sizeof(KV),cmpKV);
    /* merge max */
    int m=0;
    for(int i=0;i<bn;i++){
      if(m>0 && buf[i].key==buf[m-1].key){ if(buf[i].val>buf[m-1].val) buf[m-1].val=buf[i].val; }
      else { buf[m]=buf[i]; m++; }
    }
    maps[x+1]=malloc(sizeof(KV)*m); memcpy(maps[x+1],buf,sizeof(KV)*m); mapn[x+1]=m;
    cur=maps[x+1]; nc=m;
    if(verbose)fprintf(stderr,"x=%d states=%d\n",x,m);
  }
  int best=-1;
  for(int i=0;i<mapn[W];i++) if(maps[W][i].key==0 && maps[W][i].val>best) best=maps[W][i].val;
  return best;
}
static int lookup(int col,unsigned key){
  int lo=0,hi=mapn[col]-1;
  while(lo<=hi){int mid=(lo+hi)/2; if(maps[col][mid].key==key)return maps[col][mid].val; if(maps[col][mid].key<key)lo=mid+1; else hi=mid-1;}
  return -1000000;
}
/* reconstruct: prints placements to file */
int reconstruct(int h,int w,FILE*f){
  H=h;W=w;
  unsigned am=(1u<<H)-1;
  unsigned key=0; int cnt=0;
  int total=lookup(0,0);
  if(total<0)return -1;
  for(int x=0;x<w;x++){
    unsigned a=key&am,b=(key>>H)&am,c=(key>>(2*H))&am;
    int want=lookup(x,key);
    curx=x;ntr=0;
    unsigned char ps[8]={0};
    rec(a,b,c,0,0,ps);
    int found=-1;
    for(int t=0;t<ntr;t++){
      unsigned nk=trs[t].b | (trs[t].c<<H) | (trs[t].d<<(2*H));
      int v=lookup(x+1,nk);
      if(v>=0 && v+trs[t].np==want){found=t;break;}
    }
    if(found<0){fprintf(stderr,"recon fail at %d\n",x);return -1;}
    for(int i=0;i<trs[found].np;i++){
      int code=trs[found].ps[i]; int o=code/8, ay=code%8;
      for(int j=0;j<7;j++) fprintf(f,"%d %d ",x+ori[o][j][0],ay+ori[o][j][1]);
      fprintf(f,"\n"); cnt++;
    }
    key=trs[found].b | (trs[found].c<<H) | (trs[found].d<<(2*H));
  }
  return cnt;
}
int main(int argc,char**argv){
  mkori();
  cap=1<<22; trs=malloc(sizeof(Tr)*cap); buf=malloc(sizeof(KV)*cap);
  if(argc>3){
    int h=atoi(argv[1]),w=atoi(argv[2]);
    int v=solve_strip(h,w,1);
    fprintf(stderr,"opt(%dx%d) = %d pieces (cells %d, empty %d)\n",h,w,v,v*7,h*w-v*7);
    FILE*f=fopen(argv[3],"w");
    int c=reconstruct(h,w,f); fclose(f);
    fprintf(stderr,"reconstructed %d\n",c);
    return 0;
  }
  /* table over heights, width 47 */
  int Wd=atoi(argv[1]);
  for(int h=1;h<=7;h++){
    int v=solve_strip(h,Wd,0);
    printf("opt(%dx%d) = %d  empty=%d\n",h,Wd,v,h*Wd-v*7);
    fflush(stdout);
  }
  return 0;
}
