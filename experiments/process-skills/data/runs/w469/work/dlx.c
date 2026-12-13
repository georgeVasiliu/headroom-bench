#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
static int W=N,H=N;
static const int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
typedef struct{int x,y;}Pt;
Pt shapes[8][7]; int nsh=0;
static int normadd(Pt*c,Pt*out){
  int mx=1000,my=1000;for(int i=0;i<7;i++){if(c[i].x<mx)mx=c[i].x;if(c[i].y<my)my=c[i].y;}
  for(int i=0;i<7;i++){out[i].x=c[i].x-mx;out[i].y=c[i].y-my;}
  return 0;
}
static int cmppt(const void*a,const void*b){const Pt*p=a,*q=b;if(p->x!=q->x)return p->x-q->x;return p->y-q->y;}
static int eqs(Pt*a,Pt*b){for(int i=0;i<7;i++)if(a[i].x!=b[i].x||a[i].y!=b[i].y)return 0;return 1;}
static void addshape(Pt*c){
  Pt t[7],o[7]; memcpy(t,c,sizeof t); qsort(t,7,sizeof(Pt),cmppt); normadd(t,o);
  for(int i=0;i<nsh;i++) if(eqs(shapes[i],o)) return;
  memcpy(shapes[nsh],o,sizeof o); nsh++;
}
/* DLX */
static int C,R;
static int *L,*Rr,*U,*D,*Col,*Rowid,*Sz;
static int nodes;
static int *stk; static int stkn;
static int *solrow; static int soln; static int bestn; static int *bestsol;
static long long nodecount, nodelimit;
static int removed[N*N];
static unsigned long long rngstate;
static unsigned long long rnd(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static void cover(int c){
  L[Rr[c]]=L[c]; Rr[L[c]]=Rr[c];
  for(int i=D[c];i!=c;i=D[i]) for(int j=Rr[i];j!=i;j=Rr[j]){
    U[D[j]]=U[j]; D[U[j]]=D[j]; Sz[Col[j]]--;
  }
}
static void uncover(int c){
  for(int i=U[c];i!=c;i=U[i]) for(int j=L[i];j!=i;j=L[j]){
    Sz[Col[j]]++; U[D[j]]=j; D[U[j]]=j;
  }
  L[Rr[c]]=c; Rr[L[c]]=c;
}

static int checkmat(int tag){
  int cnt=0;
  for(int c=Rr[0];c!=0;c=Rr[c]){
    cnt++;
    if(cnt>100000){fprintf(stderr,"tag %d: loop in header\n",tag);return -1;}
    int k=0;
    for(int i=D[c];i!=c;i=D[i]){ k++; if(k>5000){fprintf(stderr,"tag %d: loop in col %d\n",tag,c);return -2;} }
    if(k!=Sz[c]){fprintf(stderr,"tag %d: col %d Sz %d actual %d\n",tag,c,Sz[c],k);return -3;}
    if(L[Rr[c]]!=c||Rr[L[c]]!=c){fprintf(stderr,"tag %d: hdr links col %d\n",tag,c);return -4;}
  }
  return 0;
}
static int aborted;
static int *grows; static int *gcellmap;
static int search(){
  if(Rr[0]==0){
    if(stkn>bestn){bestn=stkn;memcpy(bestsol,stk,sizeof(int)*stkn);}
    return 1;
  }
  if(++nodecount>nodelimit){aborted=1;return 0;}
  if(stkn>bestn){bestn=stkn;memcpy(bestsol,stk,sizeof(int)*stkn);}
  int bestc=-1,bestv=1<<30;
  for(int c=Rr[0];c!=0;c=Rr[c]){ if(Sz[c]<bestv){bestv=Sz[c];bestc=c; if(bestv<=1)break;} }
  if(bestv==0){
    static int lastc=-1;
    if(stkn==2 && lastc!=bestc){lastc=bestc;fprintf(stderr,"ZERO cell node %d at depth %d pieces:",bestc,stkn);
      for(int q=0;q<stkn;q++){int rr=bestsol[q];fprintf(stderr," [");for(int k=0;k<7;k++)fprintf(stderr,"(%d,%d)",grows[rr*7+k]%N,grows[rr*7+k]/N);fprintf(stderr,"]");}
      fprintf(stderr,"\n");}
    return 0;}
  int c=bestc;
  if(nodecount<5) fprintf(stderr,"depth %d bestc %d bestv %d\n",stkn,c,bestv);
  /* collect rows */
  int cnt=0; static int rowsbuf[256];
  for(int i=D[c];i!=c;i=D[i]) rowsbuf[cnt++]=i;
  for(int i=cnt-1;i>0;i--){int j=rnd()%(i+1);int t=rowsbuf[i];rowsbuf[i]=rowsbuf[j];rowsbuf[j]=t;}
  cover(c);
  if(checkmat(100+stkn)) {fprintf(stderr,"CHECK FAIL at depth %d after cover\n",stkn);exit(3);}
  for(int q=0;q<cnt;q++){
    int r=rowsbuf[q];
    stk[stkn++]=Rowid[r]; if(stkn<=bestn){} else {bestn=stkn; memcpy(bestsol,stk,sizeof(int)*stkn);}
    for(int j=Rr[r];j!=r;j=Rr[j]) cover(Col[j]);
    if(checkmat(200+stkn)){fprintf(stderr,"CHECK FAIL after row at depth %d\n",stkn);exit(3);}
    if(stkn==1){
      int rowid=Rowid[r]; int cov[2209]; memset(cov,0,sizeof cov);
      for(int k=0;k<7;k++) cov[grows[rowid*7+k]]=1;
      for(int tc=0;tc<N*N;tc+=97){ if(cov[tc])continue; int cnt=0;
        for(int p=0;p<R;p++){int ok=1;for(int k=0;k<7;k++)if(cov[grows[p*7+k]]){ok=0;break;} if(ok&&grows[p*7+0]>=0){int has=0;for(int k=0;k<7;k++)if(grows[p*7+k]==tc)has=1;if(has)cnt++;}}
        if(cnt!=Sz[gcellmap[tc]])fprintf(stderr,"MISMATCH cell %d,%d dlx %d brute %d\n",tc%N,tc/N,Sz[gcellmap[tc]],cnt);
      }
      fprintf(stderr,"cmp done row %d\n",rowid);
    }
    if(search()){return 1;}
    for(int j=L[r];j!=r;j=L[j]) uncover(Col[j]);
    stkn--;
    if(aborted) break;
  }
  uncover(c);
  return 0;
}
int main(int argc,char**argv){
  int holes=argc>1?atoi(argv[1]):0;
  nodelimit=argc>2?atoll(argv[2]):1000000;
  rngstate=argc>3?strtoull(argv[3],0,10):88172645463325252ULL;
  /* build shapes */
  Pt cur[7],tmp[7];
  for(int i=0;i<7;i++){cur[i].x=P[i][0];cur[i].y=P[i][1];}
  for(int r=0;r<4;r++){
    for(int i=0;i<7;i++){tmp[i].x=cur[i].y;tmp[i].y=-cur[i].x;}
    memcpy(cur,tmp,sizeof tmp); addshape(cur);
    for(int i=0;i<7;i++){tmp[i].x=-cur[i].x;tmp[i].y=cur[i].y;}
    addshape(tmp);
  }
  /* removed cells: choose holes */
  memset(removed,0,sizeof removed);
  if(holes==1){ int hc[4]={0, N-1, (N-1)*N, N*N-1}; for(int i=0;i<4;i++)removed[hc[i]]=1; }
  else if(holes==2){ /* 2x2 block center */ int cx=N/2,cy=N/2; int c[4]={(cy)*N+cx,(cy)*N+cx+1,(cy+1)*N+cx,(cy+1)*N+cx+1}; for(int i=0;i<4;i++)removed[c[i]]=1;}
  else if(holes==3){ int c[4]={0,1,N,2*N}; for(int i=0;i<4;i++)removed[c[i]]=1;}
  else if(holes==4){ for(int i=0;i<4;i++) removed[rnd()%(N*N)]=1; }
  /* count placements */
  int ncell=N*N;
  int maxrows=40000;
  int *rows=malloc(sizeof(int)*7*maxrows); int nr=0;
  for(int s=0;s<nsh;s++){
    int w=0,h=0;for(int i=0;i<7;i++){if(shapes[s][i].x+1>w)w=shapes[s][i].x+1;if(shapes[s][i].y+1>h)h=shapes[s][i].y+1;}
    for(int dx=0;dx+w<=W;dx++)for(int dy=0;dy+h<=H;dy++){
      int ok=1;
      for(int i=0;i<7;i++){int x=shapes[s][i].x+dx,y=shapes[s][i].y+dy;if(removed[y*N+x]){ok=0;break;}}
      if(!ok)continue;
      for(int i=0;i<7;i++){int x=shapes[s][i].x+dx,y=shapes[s][i].y+dy;rows[nr*7+i]=y*N+x;}
      nr++;
    }
  }
  fprintf(stderr,"rows %d\n",nr);
  int nact=0; int *cellcol=malloc(sizeof(int)*ncell);
  for(int i=0;i<ncell;i++){ if(removed[i]) cellcol[i]=-1; else cellcol[i]=nact++; }
  C=nact; R=nr;
  int total=C+1+R*7+1;
  L=malloc(sizeof(int)*total);Rr=malloc(sizeof(int)*total);U=malloc(sizeof(int)*total);D=malloc(sizeof(int)*total);Col=malloc(sizeof(int)*total);Rowid=malloc(sizeof(int)*total);Sz=malloc(sizeof(int)*total);
  int *cellmap=malloc(sizeof(int)*ncell);
  int idx=0;
  /* header */
  L[idx]=idx;Rr[idx]=idx;U[idx]=idx;D[idx]=idx;Col[idx]=-1;Rowid[idx]=-1; idx++;
  for(int c=0;c<C;c++){cellmap[c]=idx;int t=idx++;Col[t]=t;Rowid[t]=-1;Sz[t]=0;
    U[t]=D[t]=t;
    /* append to header list */
    L[t]=L[0];Rr[t]=0;Rr[L[0]]=t;L[0]=t;
  }
  for(int r=0;r<R;r++){
    int first=-1,prev=-1;
    for(int i=0;i<7;i++){
      int c=cellcol[rows[r*7+i]]; int t=idx++;Rowid[t]=r;
      int ch=cellmap[c]; Col[t]=ch;
      /* insert into column */
      U[t]=U[ch];D[t]=ch;D[U[ch]]=t;U[ch]=t;Sz[ch]++;
      if(first<0)first=t;
      if(prev>=0){Rr[prev]=t;L[t]=prev;}
      prev=t;
    }
    Rr[prev]=first;L[first]=prev;
  }
  stk=malloc(sizeof(int)*400); bestsol=malloc(sizeof(int)*400);
  bestn=0;stkn=0;nodecount=0;aborted=0;
  fprintf(stderr,"C %d R %d Rr0 %d L0 %d\n",C,R,Rr[0],L[0]); {long long s=0;int mn=1<<30,mc=-1;for(int c=0;c<C;c++){s+=Sz[c];if(Sz[c]<mn){mn=Sz[c];mc=c;}} fprintf(stderr,"sumsz %lld min %d at %d\n",s,mn,mc);}
  fprintf(stderr,"nodelimit %lld nodecount %lld\n",nodelimit,nodecount); {int k=0;for(int c=Rr[0];c!=0&&k<12;c=Rr[c],k++)fprintf(stderr,"col %d sz %d\n",c,Sz[c]);}
 grows=rows; gcellmap=cellmap;
 {for(int k=0;k<7;k++){int t=2210+k;fprintf(stderr,"node %d Rr %d L %d U %d D %d Col %d Row %d cell %d,%d\n",t,Rr[t],L[t],U[t],D[t],Col[t],Rowid[t],rows[Rowid[t]*7+k]%N,rows[Rowid[t]*7+k]/N);}}
 int found=search();
  fprintf(stderr,"found %d bestn %d nodes %lld\n",found,bestn,nodecount);
  FILE*f=fopen("out.txt","w");
  for(int i=0;i<bestn;i++){
    int r=bestsol[i];
    for(int k=0;k<7;k++){int c=grows[r*7+k];fprintf(f,"%d %d ",c%N,c/N);}
    fprintf(f,"\n");
  }
  fclose(f);
  return 0;
}
