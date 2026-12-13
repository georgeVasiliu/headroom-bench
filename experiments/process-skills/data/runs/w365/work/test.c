#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#define N 47
#define NC (N*N)
#define MAXP 20000
static int S[8][7][2], NS;
static int NP;
static int pc[MAXP*7];
static int cellstart[NC+1];
static int cellpl[MAXP*7];
static unsigned char occ[NC];
static unsigned char fit[MAXP];
static short cnt[NC];
static int pieces[400]; static int npieces;
static int best=0;
static unsigned int rs=12345;
static inline unsigned int rnd(){ rs^=rs<<13; rs^=rs>>17; rs^=rs<<5; return rs; }
static int norm7(int c[7][2],int out[7][2]){
  int mx=99,my=99,i,j;
  for(i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}
  for(i=0;i<7;i++){out[i][0]=c[i][0]-mx;out[i][1]=c[i][1]-my;}
  for(i=0;i<7;i++)for(j=i+1;j<7;j++) if(out[j][0]<out[i][0]||(out[j][0]==out[i][0]&&out[j][1]<out[i][1])){int a=out[i][0],b=out[i][1];out[i][0]=out[j][0];out[i][1]=out[j][1];out[j][0]=a;out[j][1]=b;}
  return 0;
}
static int eq7(int a[7][2],int b[7][2]){for(int i=0;i<7;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
static void gen(){
  int cur[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int tmp[7][2],n2[7][2]; NS=0;
  for(int r=0;r<4;r++){
    for(int i=0;i<7;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}
    for(int i=0;i<7;i++){cur[i][0]=tmp[i][0];cur[i][1]=tmp[i][1];}
    for(int m=0;m<2;m++){
      int t2[7][2];
      for(int i=0;i<7;i++){t2[i][0]= m? -cur[i][0]:cur[i][0]; t2[i][1]=cur[i][1];}
      norm7(t2,n2);
      int dup=0; for(int k=0;k<NS;k++) if(eq7(S[k],n2))dup=1;
      if(!dup){for(int i=0;i<7;i++){S[NS][i][0]=n2[i][0];S[NS][i][1]=n2[i][1];}NS++;}
    }
  }
}
static void genplacements(){
  NP=0;
  for(int s=0;s<NS;s++)for(int dy=-3;dy<N;dy++)for(int dx=-3;dx<N;dx++){
    int ok=1;
    for(int b=0;b<7;b++){int x=dx+S[s][b][0],y=dy+S[s][b][1]; if(x<0||x>=N||y<0||y>=N){ok=0;break;}}
    if(!ok)continue;
    for(int b=0;b<7;b++){int x=dx+S[s][b][0],y=dy+S[s][b][1]; pc[NP*7+b]=y*N+x;}
    NP++;
  }
  memset(cellstart,0,sizeof(int)*(NC+1));
  for(int p=0;p<NP;p++)for(int j=0;j<7;j++)cellstart[pc[p*7+j]+1]++;
  for(int c=0;c<NC;c++)cellstart[c+1]+=cellstart[c];
  static int fill[NC];
  memcpy(fill,cellstart,sizeof(int)*NC);
  for(int p=0;p<NP;p++)for(int j=0;j<7;j++){int c=pc[p*7+j];cellpl[fill[c]++]=p;}
}
static void recompute(){
  for(int p=0;p<NP;p++){int f=1;for(int j=0;j<7;j++)if(occ[pc[p*7+j]]){f=0;break;}fit[p]=f;}
  memset(cnt,0,sizeof(short)*NC);
  for(int p=0;p<NP;p++)if(fit[p])for(int j=0;j<7;j++)cnt[pc[p*7+j]]++;
}
static inline void placep(int p){
  for(int j=0;j<7;j++)occ[pc[p*7+j]]=1;
  for(int j=0;j<7;j++){int c=pc[p*7+j];
    for(int k=cellstart[c];k<cellstart[c+1];k++){int q=cellpl[k]; if(fit[q]){fit[q]=0;for(int jj=0;jj<7;jj++)cnt[pc[q*7+jj]]--;}}
  }
}
static short tmpcnt[NC];
static int stampP[MAXP]; static int stampC[NC]; static int curstamp=0;
static int affected[NC];
static int newdead(int q){
  curstamp++;
  for(int j=0;j<7;j++) stampC[pc[q*7+j]]=curstamp; // mark as occupied by q
  int naff=0;
  for(int j=0;j<7;j++){int c=pc[q*7+j];
    for(int k=cellstart[c];k<cellstart[c+1];k++){int r=cellpl[k];
      if(stampP[r]==curstamp)continue; stampP[r]=curstamp;
      if(fit[r]){for(int jj=0;jj<7;jj++){int cc=pc[r*7+jj]; tmpcnt[cc]=cnt[cc]-(stampC[cc]==curstamp&&0); /*placeholder*/}}
    }}
  return 0;
}
/* redo properly */
static int newdead2(int q){
  curstamp++;
  int naff=0;
  for(int j=0;j<7;j++){int cc=pc[q*7+j]; tmpcnt[cc]=cnt[cc]; if(stampC[cc]!=curstamp){stampC[cc]=curstamp;affected[naff++]=cc;}}
  for(int j=0;j<7;j++){int c=pc[q*7+j];
    for(int k=cellstart[c];k<cellstart[c+1];k++){int r=cellpl[k];
      if(stampP[r]==curstamp)continue; stampP[r]=curstamp;
      if(fit[r]){for(int jj=0;jj<7;jj++){int cc=pc[r*7+jj];
        if(stampC[cc]!=curstamp){stampC[cc]=curstamp;tmpcnt[cc]=cnt[cc];affected[naff++]=cc;}
        tmpcnt[cc]--;}}
    }}
  int dead=0;
  for(int i=0;i<naff;i++){int c=affected[i];
    int inq=0; for(int j=0;j<7;j++)if(pc[q*7+j]==c){inq=1;break;}
    if(inq)continue;
    if(!occ[c]&&tmpcnt[c]==0&&cnt[c]>0)dead++;
  }
  return dead;
}
static int greedy(int holeBudget){
  int holes=0;
  for(;;){
    int bv=1<<30,bc=-1,ties=0;
    for(int c=0;c<NC;c++) if(!occ[c]){int v=cnt[c];
      if(v<bv){bv=v;bc=c;ties=1;} else if(v==bv){ties++; if((rnd()%(unsigned)ties)==0)bc=c;}
    }
    if(bc<0)break;
    if(bv==0){
      if(holes>=holeBudget)return -1;
      occ[bc]=1;holes++;
      for(int k=cellstart[bc];k<cellstart[bc+1];k++){int q=cellpl[k];if(fit[q]){fit[q]=0;for(int jj=0;jj<7;jj++)cnt[pc[q*7+jj]]--;}}
      continue;
    }
    // candidates covering bc that fit, scored by newdead
    int cand[64],ncand=0,bd=1<<30;
    for(int k=cellstart[bc];k<cellstart[bc+1];k++){int q=cellpl[k];if(fit[q]){
      int d=newdead2(q);
      if(d<bd){bd=d;ncand=0;cand[ncand++]=q;}
      else if(d==bd&&ncand<64)cand[ncand++]=q;
    }}
    if(ncand==0)return -1;
    int chosen=cand[rnd()%(unsigned)ncand];
    pieces[npieces++]=chosen;
    placep(chosen);
  }
  return holes;
}

static void clearall(){memset(occ,0,NC);npieces=0;recompute();}
static int verifycnt(void){
  static short save[NC];
  memcpy(save,cnt,sizeof(short)*NC);
  recompute();
  int bad=0;
  for(int c=0;c<NC;c++) if(!occ[c] && save[c]!=cnt[c]){ if(bad<5)fprintf(stderr,"cell %d (x=%d y=%d) inc=%d true=%d occ=%d\n",c,c%N,c/N,save[c],cnt[c],occ[c]); bad++; }
  if(bad) fprintf(stderr,"MISMATCH %d cells\n",bad);
  return bad;
}
int main(){
  gen();genplacements();
  fprintf(stderr,"NS=%d NP=%d\n",NS,NP);
  rs=999; if(!rs)rs=1;
  clearall();
  verifycnt();
  for(int step=0;step<40;step++){
    int bv=1<<30,bc=-1;
    for(int c=0;c<NC;c++) if(!occ[c]&&cnt[c]<bv){bv=cnt[c];bc=c;}
    if(bc<0||bv==0){fprintf(stderr,"stop at step %d bv=%d\n",step,bv);break;}
    int cand[64],nc=0,bd=1<<30;
    for(int k=cellstart[bc];k<cellstart[bc+1];k++){int q=cellpl[k];if(fit[q]){int d=newdead2(q);if(d<bd){bd=d;nc=0;cand[nc++]=q;}else if(d==bd&&nc<64)cand[nc++]=q;}}
    if(nc==0){fprintf(stderr,"no cand step %d\n",step);break;}
    int q=cand[0];
    fprintf(stderr,"step %d cell %d (x=%d y=%d) cnt=%d bd=%d ncand=%d\n",step,bc,bc%N,bc/N,bv,bd,nc);
    pieces[npieces++]=q; placep(q);
    if(verifycnt()) break;
  }
  return 0;
}
