#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define W 47
static int off[8][14]={{0,2,1,2,2,2,3,2,1,1,0,0,1,0},{3,0,2,0,1,0,0,0,2,-1,3,-2,2,-2},{2,1,2,0,2,-1,2,-2,1,0,0,1,0,0},{0,3,0,2,0,1,0,0,1,2,2,3,2,2},{3,0,2,0,1,0,0,0,2,1,3,2,2,2},{0,0,1,0,2,0,3,0,1,1,0,2,1,2},{0,0,0,1,0,2,0,3,1,1,2,0,2,1},{2,0,2,1,2,2,2,3,1,1,0,0,0,1}};
static int H;
#define HS 22
#define HZ (1<<HS)
static unsigned int *hk;static int *hg,*hi;static int gen=0;
static unsigned int *cm,*nm;static unsigned char *cv,*nv;static int *cp,*np2;static signed char *ca,*na;
static int cn,nn;static int cap=3000000;
static unsigned int *tM[600];static unsigned char *tV[600];static int *tP[600];static signed char *tA[600];static int tN[600];
static unsigned char blk[W][10];
static int rx[500],ry[500],rs[500],rn;
static inline void ins(unsigned int m,int v,int p,int a){
 unsigned h=(m*2654435761u)&(HZ-1);
 while(hg[h]==gen){if(hk[h]==m){int j=hi[h];if(v>nv[j]){nv[j]=v;np2[j]=p;na[j]=a;}return;}h=(h+1)&(HZ-1);}
 hg[h]=gen;hk[h]=m;if(nn>=cap){fprintf(stderr,"OVF\n");exit(2);}
 hi[h]=nn;nm[nn]=m;nv[nn]=v;np2[nn]=p;na[nn]=a;nn++;
}
static int solve(int h){
 H=h;int tot=W*H;cn=1;cm[0]=0;cv[0]=0;cp[0]=-1;ca[0]=-1;
 for(int p=0;p<tot;p++){
  tN[p]=cn;tM[p]=malloc(4*cn);tV[p]=malloc(cn);tP[p]=malloc(4*cn);tA[p]=malloc(cn);
  memcpy(tM[p],cm,4*cn);for(int i=0;i<cn;i++){tV[p][i]=cv[i];tP[p][i]=cp[i];tA[p][i]=ca[i];}
  gen++;if(gen>1000000000){memset(hg,0,4*HZ);gen=1;}
  nn=0;int x=p/H,y=p%H;
  for(int i=0;i<cn;i++){
   unsigned int m=cm[i];int v=cv[i];
   if(((m>>y)&1)||blk[x][y]){unsigned int t=(y==H-1)?(m>>H):m;ins(t,v,i,-1);continue;}
   {unsigned int t=(y==H-1)?(m>>H):m;ins(t,v,i,9);}
   for(int s=0;s<8;s++){unsigned int t=m;int ok=1;
    for(int k=0;k<7;k++){int dx=off[s][2*k],dy=off[s][2*k+1];if(x+dx>W-1){ok=0;break;}int yy=y+dy;if(yy<0||yy>H-1){ok=0;break;}if(blk[x+dx][yy]){ok=0;break;}int b=dx*H+yy;if((t>>b)&1){ok=0;break;}t|=(1u<<b);}
    if(!ok)continue;if(y==H-1)t>>=H;ins(t,v+1,i,s);}
  }
  {unsigned int*t=cm;cm=nm;nm=t;unsigned char*u=cv;cv=nv;nv=u;int*q=cp;cp=np2;np2=q;signed char*r=ca;ca=na;na=r;}
  cn=nn;
 }
 tN[tot]=cn;tM[tot]=malloc(4*cn);tV[tot]=malloc(cn);tP[tot]=malloc(4*cn);tA[tot]=malloc(cn);
 memcpy(tM[tot],cm,4*cn);for(int i=0;i<cn;i++){tV[tot][i]=cv[i];tP[tot][i]=cp[i];tA[tot][i]=ca[i];}
 int best=-1,bi=-1;
 for(int i=0;i<cn;i++)if(cm[i]==0&&cv[i]>best){best=cv[i];bi=i;}
 rn=0;int idx=bi;
 for(int p=tot;p>=1;p--){int a=tA[p][idx];if(a>=0&&a<9){rx[rn]=(p-1)/H;ry[rn]=(p-1)%H;rs[rn]=a;rn++;}idx=tP[p][idx];if(idx<0)break;}
 for(int p=0;p<=tot;p++){free(tM[p]);free(tV[p]);free(tP[p]);free(tA[p]);}
 return best;
}
static int g[W*W];static int pl[400][7];static int npl;
static double tl;static struct timespec T0;
static double el(){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return (t.tv_sec-T0.tv_sec)+1e-9*(t.tv_nsec-T0.tv_nsec);}
static void save(char*fn){
 FILE*f=fopen(fn,"w");
 for(int i=0;i<npl;i++){for(int k=0;k<7;k++)fprintf(f,"%d %d ",pl[i][k]%W,pl[i][k]/W);fprintf(f,"\n");}
 fclose(f);
}
int main(int argc,char**argv){
 tl=argc>1?atof(argv[1]):30.0;char*fn=argc>2?argv[2]:"solution.txt";
 clock_gettime(CLOCK_MONOTONIC,&T0);
 hk=malloc(4*HZ);hg=calloc(HZ,4);hi=malloc(4*HZ);
 cm=malloc(4*cap);nm=malloc(4*cap);cv=malloc(cap);nv=malloc(cap);cp=malloc(4*cap);np2=malloc(4*cap);ca=malloc(cap);na=malloc(cap);
 for(int i=0;i<W*W;i++)g[i]=-1;npl=0;
 FILE*f=fopen(fn,"r");int v[14];
 while(1){int n=0;while(n<14&&fscanf(f,"%d",&v[n])==1)n++;if(n<14)break;
  for(int k=0;k<7;k++)pl[npl][k]=v[2*k+1]*W+v[2*k];g[pl[npl][k]]=npl;npl++;}
 fclose(f);
 fprintf(stderr,"start npl=%d\n",npl);
 int besttot=npl;save("lns_best.txt");
 srand(12345);
 int it=0;
 while(el()<tl){
  int tr=rand()&1;
  int hh=(rand()%3==0)?7:6;
  int r0=rand()%(W-hh+1);
  memset(blk,0,sizeof(blk));
  /* mark blocked: cells in band covered by pieces not fully inside */
  for(int i=0;i<npl;i++){int inside=1;
   for(int k=0;k<7;k++){int c=pl[i][k],x=c%W,y=c/W;int u=tr?y:x,w2=tr?x:y;if(w2<r0||w2>=r0+hh)inside=0;}
   if(inside)continue;
   for(int k=0;k<7;k++){int c=pl[i][k],x=c%W,y=c/W;int u=tr?y:x,w2=tr?x:y;if(w2>=r0&&w2<r0+hh)blk[u][w2-r0]=1;}}
  /* remove pieces fully inside */
  for(int i=0;i<npl;i++){int inside=1;
   for(int k=0;k<7;k++){int c=pl[i][k],x=c%W,y=c/W;int w2=tr?x:y;if(w2<r0||w2>=r0+hh)inside=0;}
   if(!inside)continue;
   for(int k=0;k<7;k++)g[pl[i][k]]=-1;
   npl--;memcpy(pl[i],pl[npl],28);i--;
   if(npl>0){for(int k=0;k<7;k++)g[pl[i<0?0:i][k]]=i;}}
  /* fix indices */
  for(int i=0;i<npl;i++)for(int k=0;k<7;k++)g[pl[i][k]]=i;
  int got=solve(hh);
  for(int i=0;i<rn;i++){int x=rx[i],y=ry[i],s=rs[i];
   int cells[7];
   for(int k=0;k<7;k++){int dx=off[s][2*k],dy=off[s][2*k+1];int u=x+dx,w2=r0+y+dy;
    int ax=tr?w2:u,ay=tr?u:w2;cells[k]=ay*W+ax;}
   for(int k=0;k<7;k++){if(g[cells[k]]!=-1){fprintf(stderr,"CLASH\n");exit(3);}pl[npl][k]=cells[k];g[cells[k]]=npl;}
   npl++;}
  it++;
  if(npl>besttot){besttot=npl;save("lns_best.txt");fprintf(stderr,"improved %d at it=%d t=%.1f\n",npl,it,el());}
 }
 fprintf(stderr,"final %d iters=%d\n",npl,it);
 save("lns_best.txt");
 return 0;
}
