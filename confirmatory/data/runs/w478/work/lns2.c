#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 47
#define NN (N*N)
unsigned char board[NN]; int inbox[NN];
int pcells[20000][7]; int pstart[NN+1]; int plist[20000]; int pn=0;
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd64(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
void normshape(int c[7][2]){int mx=999,my=999;for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}for(int i=0;i<7;i++){c[i][0]-=mx;c[i][1]-=my;}
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(c[j][0]<c[i][0]||(c[j][0]==c[i][0]&&c[j][1]<c[i][1])){int t=c[i][0];c[i][0]=c[j][0];c[j][0]=t;t=c[i][1];c[i][1]=c[j][1];c[j][1]=t;}}
int eqs(int a[7][2],int b[7][2]){for(int i=0;i<7;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
void build(){
  int cur[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cand[16][7][2];int nc=0;
  for(int r=0;r<4;r++){
    for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1];cur[i][0]=y;cur[i][1]=-x;}
    int t[7][2];for(int i=0;i<7;i++){t[i][0]=cur[i][0];t[i][1]=cur[i][1];}normshape(t);
    int dup=0;for(int i=0;i<nc;i++)if(eqs(cand[i],t))dup=1;if(!dup){memcpy(cand[nc],t,sizeof t);nc++;}
    int u[7][2];for(int i=0;i<7;i++){u[i][0]=-cur[i][0];u[i][1]=cur[i][1];}normshape(u);
    dup=0;for(int i=0;i<nc;i++)if(eqs(cand[i],u))dup=1;if(!dup){memcpy(cand[nc],u,sizeof u);nc++;}
  }
  int tmpmin[20000];pn=0;
  for(int s=0;s<nc;s++){int w=0,h=0;
    for(int i=0;i<7;i++){if(cand[s][i][0]+1>w)w=cand[s][i][0]+1;if(cand[s][i][1]+1>h)h=cand[s][i][1]+1;}
    for(int ox=0;ox+w<=N;ox++)for(int oy=0;oy+h<=N;oy++){int mn=NN;
      for(int i=0;i<7;i++){int x=ox+cand[s][i][0],y=oy+cand[s][i][1];int id=y*N+x;pcells[pn][i]=id;if(id<mn)mn=id;}
      tmpmin[pn]=mn;pn++;}}
  for(int i=1;i<pn;i++){int j=i;while(j>0&&tmpmin[j-1]>tmpmin[j]){int t=tmpmin[j];tmpmin[j]=tmpmin[j-1];tmpmin[j-1]=t;int tm[7];memcpy(tm,pcells[j],sizeof tm);memcpy(pcells[j],pcells[j-1],sizeof tm);memcpy(pcells[j-1],tm,sizeof tm);j--;}}
  int idx=0;for(int c=0;c<=NN;c++){pstart[c]=idx;while(idx<pn&&tmpmin[idx]==c){plist[idx]=idx;idx++;}}
}
int sol[400],np=0;
void fillgreedy(){
  for(int p=0;p<NN;p++){
    if(board[p])continue;
    int s=pstart[p],e=pstart[p+1]; int cands[64];int nc2=0;
    for(int ii=s;ii<e&&nc2<64;ii++){int pi=plist[ii];int*c=pcells[pi];int ok=1;
      for(int j=0;j<7;j++)if(board[c[j]]){ok=0;break;} if(ok)cands[nc2++]=pi;}
    if(nc2==0){board[p]=2;continue;}
    int pick=cands[rnd64()%nc2];
    for(int j=0;j<7;j++)board[pcells[pick][j]]=1;
    sol[np++]=pick;
  }
}
int region[900]; int rn=0;
int bestloc; int locpath[400]; int loclen; int bpath[400]; int blen;
long long nodes,nodelim;
void dfsr(int k,int placed){
  while(k<rn&&board[region[k]])k++;
  if(k==rn){ if(placed>bestloc){bestloc=placed;blen=loclen;memcpy(bpath,locpath,loclen*sizeof(int));} return;}
  if(nodes++>nodelim)return;
  int rem=0; for(int i=k;i<rn;i++) if(!board[region[i]])rem++;
  if(placed+rem/7<=bestloc)return;
  int p=region[k]; int s=pstart[p],e=pstart[p+1];
  if(e>s){ int start=(int)(rnd64()%(unsigned long long)(e-s));
  for(int q=0;q<e-s;q++){
    int ii=s+(q+start)%(e-s);
    int pi=plist[ii];int*c=pcells[pi];int ok=1;
    for(int j=0;j<7;j++){ if(board[c[j]]||!inbox[c[j]]){ok=0;break;} }
    if(!ok)continue;
    for(int j=0;j<7;j++)board[c[j]]=1;
    locpath[loclen++]=pi; dfsr(k,placed+1); loclen--;
    for(int j=0;j<7;j++)board[c[j]]=0;
  }}
  dfsr(k+1,placed);
}
int main(int argc,char**argv){
  double tl=atof(argv[1]);
  build();
  // init: several greedy restarts
  int bnp=0; int bs[400]; unsigned char bboard[NN];
  for(int t=0;t<3000;t++){ memset(board,0,NN);np=0;fillgreedy(); if(np>bnp){bnp=np;memcpy(bs,sol,np*sizeof(int));memcpy(bboard,board,NN);} }
  memcpy(board,bboard,NN); memcpy(sol,bs,bnp*sizeof(int)); np=bnp;
  fprintf(stderr,"init %d\n",bnp);
  clock_t t0=clock(); long long it=0,acc=0;
  while(1){
    if((it&15)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tl)break;
    it++;
    static unsigned char tb[NN]; static int ts[400]; int tnp;
    memcpy(tb,board,NN); memcpy(ts,sol,np*sizeof(int)); tnp=np;
    int cx,cy;
    if((rnd64()&3)&&np>0){int pi=ts[rnd64()%tnp];int c0=pcells[pi][0];cx=c0%N;cy=c0/N;}
    else {cx=rnd64()%N;cy=rnd64()%N;}
    int r=3+(int)(rnd64()%5);
    int x0=cx-r<0?0:cx-r, x1=cx+r>=N?N-1:cx+r;
    int y0=cy-r<0?0:cy-r, y1=cy+r>=N?N-1:cy+r;
    int bx0=999,bx1=-1,by0=999,by1=-1;
    int newnp=0; static int ts2[400];
    for(int i=0;i<tnp;i++){int pi=ts[i];int in=0;
      for(int j=0;j<7;j++){int x=pcells[pi][j]%N,y=pcells[pi][j]/N; if(x>=x0&&x<=x1&&y>=y0&&y<=y1){in=1;break;}}
      if(in){for(int j=0;j<7;j++){int id=pcells[pi][j];board[id]=0;int x=id%N,y=id/N;
          if(x<bx0)bx0=x;if(x>bx1)bx1=x;if(y<by0)by0=y;if(y>by1)by1=y;}}
      else ts2[newnp++]=pi;}
    np=newnp; memcpy(sol,ts2,newnp*sizeof(int));
    if(bx1<0){ memcpy(board,tb,NN); memcpy(sol,ts,tnp*sizeof(int)); np=tnp; continue; }
    memset(inbox,0,NN); rn=0;
    for(int y=by0;y<=by1;y++)for(int x=bx0;x<=bx1;x++){int id=y*N+x;inbox[id]=1;if(board[id]==2)board[id]=0;region[rn++]=id;}
    bestloc=0;loclen=0;blen=0;nodes=0;nodelim=4000;
    dfsr(0,0);
    int total=np+blen;
    if(total>bnp || (total==bnp && (rnd64()&1))){
      for(int i=0;i<blen;i++){int pi=bpath[i];for(int j=0;j<7;j++)board[pcells[pi][j]]=1;sol[np++]=pi;}
      if(total>bnp){bnp=total;memcpy(bs,sol,np*sizeof(int));memcpy(bboard,board,NN);acc++;fprintf(stderr,"it %lld best %d\n",it,bnp);}
      else { memcpy(board,tb,NN); memcpy(sol,ts,tnp*sizeof(int)); np=tnp; }
    } else { memcpy(board,tb,NN); memcpy(sol,ts,tnp*sizeof(int)); np=tnp; }
  }
  fprintf(stderr,"done it=%lld best=%d acc=%lld\n",it,bnp,acc);
  FILE*f=fopen("lns2_best.txt","w");
  for(int i=0;i<bnp;i++){for(int j=0;j<7;j++)fprintf(f,"%d %d ",pcells[bs[i]][j]%N,pcells[bs[i]][j]/N);fprintf(f,"\n");}
  fclose(f);
  return 0;
}
