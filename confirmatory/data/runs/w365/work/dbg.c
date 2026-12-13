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
static unsigned char ishole[NC];
static unsigned char fit[MAXP];
static short cnt[NC];
static int pieces[400]; static int npieces;
static int best=0;
static int bestp[400];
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
static int greedy(int holeBudget,int randomize){
  int holes=0;(void)holeBudget;
  for(;;){
    int bv=1<<30,bc=-1,ties=0;
    for(int c=0;c<NC;c++) if(!occ[c]){int v=cnt[c];
      if(v<bv){bv=v;bc=c;ties=1;} else if(v==bv){ties++; if((rnd()%(unsigned)ties)==0)bc=c;}
    }
    if(bc<0)break;
    if(bv==0){
      {int neg=0,z=0;for(int c=0;c<NC;c++)if(!occ[c]){if(cnt[c]<0)neg++;else if(cnt[c]==0)z++;}
       fprintf(stderr,"DEAD cell %d (x=%d y=%d) npieces=%d neg=%d zero=%d\n",bc,bc%N,bc/N,npieces,neg,z);}
      return npieces;
      occ[bc]=1;ishole[bc]=1;holes++;
      for(int k=cellstart[bc];k<cellstart[bc+1];k++){int q=cellpl[k];if(fit[q]){fit[q]=0;for(int jj=0;jj<7;jj++)cnt[pc[q*7+jj]]--;}}
      continue;
    }
    int chosen=-1,t=0;
    if(randomize){
      for(int k=cellstart[bc];k<cellstart[bc+1];k++){int q=cellpl[k];if(fit[q]){t++;if((rnd()%(unsigned)t)==0)chosen=q;}}
    } else {
      // heuristic: prefer placement maximizing sum of cnt over its cells
      long bsv=-1;
      for(int k=cellstart[bc];k<cellstart[bc+1];k++){int q=cellpl[k];if(fit[q]){long s=0;for(int jj=0;jj<7;jj++)s+=cnt[pc[q*7+jj]]; if(s>bsv){bsv=s;chosen=q;t=1;} else if(s==bsv){t++; if((rnd()%(unsigned)t)==0)chosen=q;}}}
    }
    if(chosen<0)return -1;
    pieces[npieces++]=chosen;
    placep(chosen);
  }
  return holes;
}
static void clearall(){memset(occ,0,NC);memset(ishole,0,NC);npieces=0;recompute();}
static void savebest(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<npieces;i++){int p=pieces[i];for(int j=0;j<7;j++){fprintf(f,"%d %d",pc[p*7+j]%N,pc[p*7+j]/N);if(j<6)fprintf(f," ");}fprintf(f,"\n");}
  fclose(f);
}
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):20.0;
  unsigned int seed=argc>2?(unsigned)atoi(argv[2]):12345;
  rs=seed*2654435761u+1; if(!rs)rs=1;
  gen();genplacements();
  fprintf(stderr,"NS=%d NP=%d\n",NS,NP);
  clock_t t0=clock();
  int mode=argc>3?atoi(argv[3]):0;
  if(mode==0){
    int it=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
      clearall();
      int r=greedy(4,1);
      it++;
      if(r>=0&&npieces>best){best=npieces;savebest("/work/best.txt");
        fprintf(stderr,"iter %d pieces %d holes %d t=%.1f\n",it,best,r,(double)(clock()-t0)/CLOCKS_PER_SEC);}
    }
    fprintf(stderr,"restarts=%d best=%d\n",it,best);
  } else {
    // local search from scratch-greedy best
    clearall(); greedy(4,1);
    best=npieces; savebest("/work/best.txt");
    fprintf(stderr,"init %d\n",best);
    // keep state copies
    static unsigned char occS[NC],holeS[NC]; static int piecesS[400]; static int npS; static int bestfitpieces[400]; static int bestnp;
    static unsigned char bocc[NC],bhole[NC];
    memcpy(bocc,occ,NC);memcpy(bhole,ishole,NC);memcpy(bestfitpieces,pieces,sizeof(int)*npieces);bestnp=npieces;
    long it=0;
    double T=0.6;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
      memcpy(occS,occ,NC);memcpy(holeS,ishole,NC);memcpy(piecesS,pieces,sizeof(int)*npieces);npS=npieces;
      int oldp=npieces;
      // pick random cell, remove pieces within radius R
      int c=rnd()%NC; int cx=c%N, cy=c/N; int R=1+(rnd()%3);
      int np=0; int keep[400];
      for(int i=0;i<npieces;i++){int p=pieces[i];int rem=0;
        for(int j=0;j<7;j++){int cc=pc[p*7+j];int dx=abs(cc%N-cx),dy=abs(cc/N-cy);if(dx<=R&&dy<=R){rem=1;break;}}
        if(rem){for(int j=0;j<7;j++){int cc=pc[p*7+j];occ[cc]=0;ishole[cc]=0;}} else keep[np++]=p;
      }
      memcpy(pieces,keep,sizeof(int)*np);npieces=np;
      recompute();
      int r=greedy(4,1);
      it++;
      int newp=npieces;
      int accept=0;
      if(r>=0&&(newp>=oldp))accept=1;
      else if(r>=0&&newp<oldp){ double pr=exp((newp-oldp)/T); if((rnd()%1000000)/1000000.0<pr)accept=1; }
      if(accept){
        if(newp>bestnp){bestnp=newp;memcpy(bocc,occ,NC);memcpy(bhole,ishole,NC);memcpy(bestfitpieces,pieces,sizeof(int)*newp);
          // save
          FILE*f=fopen("/work/best.txt","w");
          for(int i=0;i<newp;i++){int p=pieces[i];for(int j=0;j<7;j++){fprintf(f,"%d %d",pc[p*7+j]%N,pc[p*7+j]/N);if(j<6)fprintf(f," ");}fprintf(f,"\n");}
          fclose(f);
          fprintf(stderr,"it %ld best %d t=%.1f\n",it,bestnp,(double)(clock()-t0)/CLOCKS_PER_SEC);
        }
      } else {
        memcpy(occ,occS,NC);memcpy(ishole,holeS,NC);memcpy(pieces,piecesS,sizeof(int)*npS);npieces=npS;recompute();
      }
    }
    fprintf(stderr,"iters=%ld best=%d\n",it,bestnp);
  }
  return 0;
}
