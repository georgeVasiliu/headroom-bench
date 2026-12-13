#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define W 47
#define MAXH 10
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
}
#define HS 22
#define HASHSZ (1<<HS)
static unsigned int *hkey; static int *hgen,*hidx; static int gen=0;
static unsigned int *cm,*nm2; static unsigned char *cv,*nv; static int *cpar,*npar; static signed char *cact,*nact;
static int curN,nextN;
static int cap=3000000;
#define NACT 10
static unsigned int *tM[MAXH*W+2]; static unsigned char *tV[MAXH*W+2]; static int *tPAR[MAXH*W+2]; static signed char *tACT[MAXH*W+2]; static int tN[MAXH*W+2];
static int curPar; static int curAct;
static inline void hins(unsigned int mask,int val,int par,int act){
  unsigned h=(mask*2654435761u)&(HASHSZ-1);
  while(hgen[h]==gen){ if(hkey[h]==mask){ int j=hidx[h]; if(val>nv[j]){nv[j]=(unsigned char)val;npar[j]=par;nact[j]=(signed char)act;} return;} h=(h+1)&(HASHSZ-1); }
  hgen[h]=gen; hkey[h]=mask;
  if(nextN>=cap){fprintf(stderr,"OVERFLOW\n");exit(2);}
  hidx[h]=nextN; nm2[nextN]=mask; nv[nextN]=(unsigned char)val; npar[nextN]=par; nact[nextN]=(signed char)act; nextN++;
}
static int run(int h){
  H=h; int total=W*H;
  curN=1; cm[0]=0; cv[0]=0; cpar[0]=-1; cact[0]=-1;
  for(int p=0;p<total;p++){
    tN[p]=curN; tM[p]=malloc(sizeof(unsigned int)*curN); tV[p]=malloc(curN);
    tPAR[p]=malloc(sizeof(int)*curN); tACT[p]=malloc(curN);
    memcpy(tM[p],cm,sizeof(unsigned int)*curN);
    for(int i=0;i<curN;i++){tV[p][i]=cv[i];tPAR[p][i]=cpar[i];tACT[p][i]=cact[i];}
    gen++; if(gen>1000000000){memset(hgen,0,sizeof(int)*HASHSZ);gen=1;}
    nextN=0;
    int x=p/H, y=p%H;
    for(int i=0;i<curN;i++){
      unsigned int mask=cm[i]; int val=cv[i];
      if((mask>>y)&1){ unsigned int t=(y==H-1)?(mask>>H):mask; hins(t,val,i,-1); continue; }
      { unsigned int t=(y==H-1)?(mask>>H):mask; hins(t,val,i,NACT-1); }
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
        hins(t,val+1,i,s);
      }
    }
    { unsigned int*tm=cm;cm=nm2;nm2=tm; unsigned char*tv=cv;cv=nv;nv=tv; int*tp=cpar;cpar=npar;npar=tp; signed char*ta=cact;cact=nact;nact=ta; }
    curN=nextN;
  }
  tN[total]=curN; tM[total]=malloc(sizeof(unsigned int)*curN); tV[total]=malloc(curN);
  tPAR[total]=malloc(sizeof(int)*curN); tACT[total]=malloc(curN);
  memcpy(tM[total],cm,sizeof(unsigned int)*curN);
  for(int i=0;i<curN;i++){tV[total][i]=cv[i];tPAR[total][i]=cpar[i];tACT[total][i]=cact[i];}
  int best=0,bi=-1;
  for(int i=0;i<curN;i++)if(cm[i]==0&&cv[i]>best){best=cv[i];bi=i;}
  int nsol=0; static int rx[500],ry[500],rs[500];
  int idx=bi;
  for(int p=total;p>=1;p--){
    int a=tACT[p][idx];
    if(a>=0&&a<NACT-1){ int pp=p-1; rx[nsol]=pp/H; ry[nsol]=pp%H; rs[nsol]=a; nsol++; }
    idx=tPAR[p][idx];
    if(idx<0)break;
  }
  int maxst=0; for(int p=0;p<=total;p++)if(tN[p]>maxst)maxst=tN[p];
  fprintf(stderr,"h=%d BEST=%d ub=%d recon=%d maxstates=%d\n",H,best,W*H/7,nsol,maxst);
  char fn[64]; sprintf(fn,"band_%d.txt",H); FILE*f=fopen(fn,"w");
  for(int i=0;i<nsol;i++)fprintf(f,"%d %d %d\n",rx[i],ry[i],rs[i]);
  fclose(f);
  for(int p=0;p<=total;p++){free(tM[p]);free(tV[p]);free(tPAR[p]);free(tACT[p]);}
  return best;
}
int main(int argc,char**argv){
  genShapes();
  hkey=malloc(sizeof(unsigned int)*HASHSZ);hgen=calloc(HASHSZ,sizeof(int));hidx=malloc(sizeof(int)*HASHSZ);
  cm=malloc(sizeof(unsigned int)*cap);nm2=malloc(sizeof(unsigned int)*cap);
  cv=malloc(cap);nv=malloc(cap); cpar=malloc(sizeof(int)*cap);npar=malloc(sizeof(int)*cap);
  cact=malloc(cap);nact=malloc(cap);
  int hmax=argc>1?atoi(argv[1]):8;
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
