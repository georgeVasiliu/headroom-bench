#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define W 47
#define MAXH 8
static int H;
static int off[8][7][2]; static int nshapes;
static int normcmp(int a[7][2],int b[7][2]){for(int i=0;i<7;i++){if(a[i][0]!=b[i][0])return a[i][0]-b[i][0];if(a[i][1]!=b[i][1])return a[i][1]-b[i][1];}return 0;}
static void norm7(int c[7][2],int o[7][2]){int mx=99,my=99;for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}for(int i=0;i<7;i++){o[i][0]=c[i][0]-mx;o[i][1]=c[i][1]-my;}}
static void genShapes(){
  int cur[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cand[8][7][2]; int nc=0;
  for(int r=0;r<4;r++){
    int t[7][2]; for(int i=0;i<7;i++){t[i][0]=cur[i][1];t[i][1]=-cur[i][0];} memcpy(cur,t,sizeof(t));
    int o[7][2]; norm7(cur,o);
    int dup=0; for(int k=0;k<nc;k++)if(normcmp(cand[k],o)==0)dup=1;
    if(!dup){memcpy(cand[nc],o,sizeof(o));nc++;}
    int m[7][2]; for(int i=0;i<7;i++){m[i][0]=-cur[i][0];m[i][1]=cur[i][1];} norm7(m,o);
    dup=0; for(int k=0;k<nc;k++)if(normcmp(cand[k],o)==0)dup=1;
    if(!dup){memcpy(cand[nc],o,sizeof(o));nc++;}
  }
  nshapes=nc;
  for(int s=0;s<nshapes;s++){
    int bx=99,by=99;
    for(int i=0;i<7;i++){int x=cand[s][i][0],y=cand[s][i][1]; if(x<bx||(x==bx&&y<by)){bx=x;by=y;}}
    for(int i=0;i<7;i++){off[s][i][0]=cand[s][i][0]-bx;off[s][i][1]=cand[s][i][1]-by;}
  }
  for(int s=0;s<nshapes;s++){fprintf(stderr,"shape %d:",s);for(int i=0;i<7;i++)fprintf(stderr," (%d,%d)",off[s][i][0],off[s][i][1]);fprintf(stderr,"\n");}
}
#define HS 20
#define HASHSZ (1<<HS)
static unsigned int *hkey; static int *hval; static int *hgen; static int gen=0;
static unsigned int *cm,*nm2; static unsigned char *cv,*nv; static int curN,nextN;
static int cap=400000;
static unsigned int *tblM[MAXH*W+2]; static unsigned char *tblV[MAXH*W+2]; static int tblN[MAXH*W+2];
static inline void hins(unsigned int mask,int val){
  unsigned h=(mask*2654435761u)&(HASHSZ-1);
  while(hgen[h]==gen){ if(hkey[h]==mask){ if(val>hval[h])hval[h]=val; return;} h=(h+1)&(HASHSZ-1); }
  hgen[h]=gen; hkey[h]=mask; hval[h]=val;
  if(nextN>=cap){fprintf(stderr,"OVERFLOW states\n");exit(2);}
  nm2[nextN]=mask; nv[nextN]=(unsigned char)val; nextN++;
}
static int lookup(int p,unsigned int mask,int val){
  for(int i=0;i<tblN[p];i++)if(tblM[p][i]==mask)return tblV[p][i]==val;
  return 0;
}
static int run(int h){
  H=h; int total=W*H;
  curN=1; cm[0]=0; cv[0]=0;
  for(int p=0;p<total;p++){
    tblN[p]=curN; tblM[p]=malloc(sizeof(unsigned int)*curN); tblV[p]=malloc(curN);
    memcpy(tblM[p],cm,sizeof(unsigned int)*curN);
    for(int i=0;i<curN;i++)tblV[p][i]=cv[i];
    gen++; if(gen>1000000000){memset(hgen,0,sizeof(int)*HASHSZ);gen=1;}
    nextN=0;
    int x=p/H, y=p%H;
    for(int i=0;i<curN;i++){
      unsigned int mask=cm[i]; int val=cv[i];
      if((mask>>y)&1){ unsigned int t=(y==H-1)?(mask>>H):mask; hins(t,val); continue; }
      { unsigned int t=(y==H-1)?(mask>>H):mask; hins(t,val); }
      for(int s=0;s<nshapes;s++){
        unsigned int t=mask; int ok=1;
        for(int k=0;k<7;k++){
          int dx=off[s][k][0],dy=off[s][k][1];
          if(x+dx>W-1){ok=0;break;}
          int yy=y+dy; if(yy<0||yy>H-1){ok=0;break;}
          int bit=dx*H+yy;
          if((t>>bit)&1){ok=0;break;}
          t|=(1u<<bit);
        }
        if(!ok)continue;
        if(y==H-1)t>>=H;
        hins(t,val+1);
      }
    }
    if(p<6)fprintf(stderr,"p=%d x=%d y=%d curN=%d nextN=%d\n",p,x,y,curN,nextN);
    unsigned int*tm=cm;cm=nm2;nm2=tm; unsigned char*tv=cv;cv=nv;nv=tv;
    curN=nextN;
  }
  int best=0;
  for(int i=0;i<curN;i++)if(cm[i]==0&&cv[i]>best)best=cv[i];
  /* reconstruct */
  unsigned int mask=0; int val=best; int nsol=0;
  static int rx[500],ry[500],rs[500];
  for(int p=0;p<total;p++){
    int x=p/H,y=p%H; unsigned int t=(y==H-1)?(mask>>H):mask;
    if((mask>>y)&1){ mask=t; continue; }
    if(lookup(p+1,t,val)){ mask=t; continue; }
    int done=0;
    for(int s=0;s<nshapes&&!done;s++){
      unsigned int u=mask; int ok=1;
      for(int k=0;k<7;k++){int dx=off[s][k][0],dy=off[s][k][1];
        if(x+dx>W-1){ok=0;break;} int yy=y+dy; if(yy<0||yy>H-1){ok=0;break;}
        int bit=dx*H+yy; if((u>>bit)&1){ok=0;break;} u|=(1u<<bit);}
      if(!ok)continue;
      if(y==H-1)u>>=H;
      if(lookup(p+1,u,val+1)){ rx[nsol]=x;ry[nsol]=y;rs[nsol]=s;nsol++; mask=u; val++; done=1; }
    }
    if(!done){fprintf(stderr,"RECON FAIL h=%d p=%d\n",H,p);break;}
  }
  fprintf(stderr,"h=%d BEST=%d ub=%d pieces=%d\n",H,best,W*H/7,nsol);
  char fn[64]; sprintf(fn,"band_%d.txt",H); FILE*f=fopen(fn,"w");
  for(int i=0;i<nsol;i++)fprintf(f,"%d %d %d\n",rx[i],ry[i],rs[i]);
  fclose(f);
  for(int p=0;p<total;p++){free(tblM[p]);free(tblV[p]);}
  return best;
}
int main(int argc,char**argv){
  genShapes();
  hkey=malloc(sizeof(unsigned int)*HASHSZ);hval=malloc(sizeof(int)*HASHSZ);hgen=calloc(HASHSZ,sizeof(int));
  cm=malloc(sizeof(unsigned int)*cap);nm2=malloc(sizeof(unsigned int)*cap);
  cv=malloc(cap);nv=malloc(cap);
  int hmax=argc>1?atoi(argv[1]):6;
  static int res[MAXH]; memset(res,0,sizeof(res));
  for(int h=1;h<=hmax;h++){
    struct timespec a,b;clock_gettime(CLOCK_MONOTONIC,&a);
    res[h]=run(h);
    clock_gettime(CLOCK_MONOTONIC,&b);
    fprintf(stderr,"h=%d pieces=%d time=%.2f\n",h,res[h],(b.tv_sec-a.tv_sec)+1e-9*(b.tv_nsec-a.tv_nsec));
  }
  static int dp[64],ch[64]; dp[0]=0;
  for(int t=1;t<=W;t++){dp[t]=-1000000;ch[t]=0;
    for(int h=1;h<=hmax;h++)if(t-h>=0&&dp[t-h]>-1000000&&res[h]>0&&dp[t-h]+res[h]>dp[t]){dp[t]=dp[t-h]+res[h];ch[t]=h;}}
  fprintf(stderr,"combine best=%d\n",dp[W]);
  FILE*out=fopen("band_sol.txt","w");
  int t=W,offy=0;
  while(t>0){int h=ch[t]; if(!h){fprintf(stderr,"fail\n");break;}
    char fn[64];sprintf(fn,"band_%d.txt",h);FILE*f=fopen(fn,"r");
    int x,y,s; while(fscanf(f,"%d %d %d",&x,&y,&s)==3){
      for(int k=0;k<7;k++)fprintf(out,"%d %d ",x+off[s][k][0],y+off[s][k][1]+offy);
      fprintf(out,"\n");}
    fclose(f); offy+=h; t-=h;}
  fclose(out);
  fprintf(stderr,"done offy=%d\n",offy);
  return 0;
}
