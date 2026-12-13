#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 20

static int L[N][N], BL[N][N];
static int ic[N][N];
static int tot, best;
static int inS[N];
static int aff[40][2], oldv[40], newv[40], naff;
static unsigned long long rs;

static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rndd(void){ return (double)(rnd()>>11)*(1.0/9007199254740992.0); }
static inline int rndi(int n){ return (int)(rnd()%(unsigned long long)n); }

static int paircount(int a,int b){
  int c=0;
  for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)
    if(L[a][i]==L[b][j]&&L[a][j]==L[b][i])c++;
  return c;
}
static void recompute(void){
  tot=0;
  for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){ic[a][b]=paircount(a,b);tot+=ic[a][b];}
}
static int restcount(int a,int b){
  int c=0;
  for(int i=0;i<N;i++){
    if(!inS[i])continue;
    for(int j=i+1;j<N;j++) if(L[a][i]==L[b][j]&&L[a][j]==L[b][i])c++;
    for(int j=0;j<i;j++) if(!inS[j]&&L[a][i]==L[b][j]&&L[a][j]==L[b][i])c++;
  }
  return c;
}
/* apply swap of entries between rows r1,r2 on columns S; returns delta; newv holds new restricted counts */
static int apply(int r1,int r2,int*S,int k){
  memset(inS,0,sizeof inS);
  for(int i=0;i<k;i++)inS[S[i]]=1;
  naff=0;
  for(int x=0;x<N;x++){ if(x==r1)continue; int a=r1<x?r1:x,b=r1<x?x:r1;
     aff[naff][0]=a;aff[naff][1]=b;oldv[naff]=restcount(a,b);naff++; }
  for(int x=0;x<N;x++){ if(x==r2||x==r1)continue; int a=r2<x?r2:x,b=r2<x?x:r2;
     aff[naff][0]=a;aff[naff][1]=b;oldv[naff]=restcount(a,b);naff++; }
  for(int i=0;i<k;i++){int t=L[r1][S[i]];L[r1][S[i]]=L[r2][S[i]];L[r2][S[i]]=t;}
  int d=0;
  for(int q=0;q<naff;q++){int nv=restcount(aff[q][0],aff[q][1]);newv[q]=nv;d+=nv-oldv[q];}
  return d;
}
static void acceptm(int d){
  tot+=d;
  for(int q=0;q<naff;q++) ic[aff[q][0]][aff[q][1]]+=newv[q]-oldv[q];
}
static void undo(int r1,int r2,int*S,int k){
  for(int i=0;i<k;i++){int t=L[r1][S[i]];L[r1][S[i]]=L[r2][S[i]];L[r2][S[i]]=t;}
}

/* ---------- initial squares ---------- */
static int d20(int g,int h){
  int a=g/10,i=g%10,b=h/10,j=h%10;
  if(a==0&&b==0) return (i+j)%10;
  if(a==0&&b==1) return 10+(((j-i)%10)+10)%10;
  if(a==1&&b==0) return 10+(i+j)%10;
  return (((j-i)%10)+10)%10;
}
static void init_dihedral(void){ for(int g=0;g<N;g++)for(int h=0;h<N;h++)L[g][h]=d20(g,h); }
static void init_z2z2z5(void){
  for(int g=0;g<N;g++)for(int h=0;h<N;h++){
    int a=g/5,b=g%5,c=h/5,d=h%5;
    L[g][h]=(a^c)*5+((b+d)%5);
  }
}
static void init_frob(void){ /* Z5 : Z4 ; (a,b)*(c,d)=(a+2^b c, b+d) */
  int p2[4]={1,2,4,3};
  for(int g=0;g<N;g++)for(int h=0;h<N;h++){
    int a=g/4,b=g%4,c=h/4,d=h%4;
    L[g][h]=((a+p2[b]*c)%5)*4+((b+d)%4);
  }
}
static int colHas[N][N], matchSym[N], vis[N];
static int tryK(int c){
  int order[N]; for(int i=0;i<N;i++)order[i]=i;
  for(int i=N-1;i>0;i--){int j=rndi(i+1);int t=order[i];order[i]=order[j];order[j]=t;}
  for(int oi=0;oi<N;oi++){
    int s=order[oi];
    if(colHas[c][s]||vis[s])continue;
    vis[s]=1;
    if(matchSym[s]<0||tryK(matchSym[s])){matchSym[s]=c;return 1;}
  }
  return 0;
}
static void init_random(void){
  memset(colHas,0,sizeof colHas);
  for(int r=0;r<N;r++){
    for(int s=0;s<N;s++)matchSym[s]=-1;
    int order[N]; for(int i=0;i<N;i++)order[i]=i;
    for(int i=N-1;i>0;i--){int j=rndi(i+1);int t=order[i];order[i]=order[j];order[j]=t;}
    for(int oi=0;oi<N;oi++){ int c=order[oi]; memset(vis,0,sizeof vis); if(!tryK(c)){fprintf(stderr,"match fail\n");exit(1);} }
    for(int s=0;s<N;s++){ L[r][matchSym[s]]=s; colHas[matchSym[s]][s]=1; }
  }
  /* random isotopy */
  int pr[N],pc[N],ps[N];
  for(int i=0;i<N;i++){pr[i]=i;pc[i]=i;ps[i]=i;}
  for(int i=N-1;i>0;i--){int j=rndi(i+1);int t=pr[i];pr[i]=pr[j];pr[j]=t;}
  for(int i=N-1;i>0;i--){int j=rndi(i+1);int t=pc[i];pc[i]=pc[j];pc[j]=t;}
  for(int i=N-1;i>0;i--){int j=rndi(i+1);int t=ps[i];ps[i]=ps[j];ps[j]=t;}
  int T[N][N];
  for(int r=0;r<N;r++)for(int c=0;c<N;c++)T[pr[r]][pc[c]]=ps[L[r][c]];
  memcpy(L,T,sizeof L);
}
static void isotopy_rand(void){
  int pr[N],pc[N],ps[N];
  for(int i=0;i<N;i++){pr[i]=i;pc[i]=i;ps[i]=i;}
  for(int i=N-1;i>0;i--){int j=rndi(i+1);int t=pr[i];pr[i]=pr[j];pr[j]=t;}
  for(int i=N-1;i>0;i--){int j=rndi(i+1);int t=pc[i];pc[i]=pc[j];pc[j]=t;}
  for(int i=N-1;i>0;i--){int j=rndi(i+1);int t=ps[i];ps[i]=ps[j];ps[j]=t;}
  int T[N][N];
  for(int r=0;r<N;r++)for(int c=0;c<N;c++)T[pr[r]][pc[c]]=ps[L[r][c]];
  memcpy(L,T,sizeof L);
}
static void save(const char*out){
  FILE*f=fopen(out,"w");
  for(int r=0;r<N;r++){for(int c=0;c<N;c++)fprintf(f,c?" %d":"%d",BL[r][c]);fprintf(f,"\n");}
  fclose(f);
}
static int load(const char*in){
  FILE*f=fopen(in,"r"); if(!f)return 0;
  for(int r=0;r<N;r++)for(int c=0;c<N;c++) if(fscanf(f,"%d",&L[r][c])!=1){fclose(f);return 0;}
  fclose(f); return 1;
}

int main(int argc,char**argv){
  int seed=atoi(argv[1]);
  double secs=atof(argv[2]);
  const char*out=argv[3];
  int mode=argc>4?atoi(argv[4]):0;
  rs=(unsigned long long)seed*88172645463325252ULL+1234567ULL;
  for(int i=0;i<100;i++)rnd();

  if(mode==0)init_dihedral();
  else if(mode==1)init_random();
  else if(mode==2)init_frob();
  else if(mode==3)init_z2z2z5();
  else if(mode==5){ if(!load(out)){fprintf(stderr,"load failed\n");return 1;} }
  recompute();
  best=tot; memcpy(BL,L,sizeof L); save(out);
  fprintf(stderr,"start %d\n",tot);

  clock_t t0=clock();
  long long iters=0, tries=0;
  int restart=0;
  while(1){
    double T0=8.0,T1=0.3;
    int niter=100000;
    for(int it=0;it<niter;it++){
      double T=T0*pow(T1/T0,(double)it/niter);
      int r1=rndi(N),r2=rndi(N); while(r2==r1)r2=rndi(N);
      double u=rndd(); int kk;
      if(u<0.35)kk=1; else if(u<0.7)kk=2; else if(u<0.9)kk=3; else kk=5;
      int S[N];
      for(int i=0;i<kk;i++){int c,dup;do{c=rndi(N);dup=0;for(int j=0;j<i;j++)if(S[j]==c)dup=1;}while(dup);S[i]=c;}
      int d=apply(r1,r2,S,kk);
      if(d>0||d==0||rndd()<exp((double)d/T)) acceptm(d); else undo(r1,r2,S,kk);
      iters++;
      if(tot>best){ best=tot; memcpy(BL,L,sizeof L); save(out); }
    }
    /* restart: kick from best (or fresh random square) */
    restart++;
    if(restart%4==0){
      init_random();
    } else {
      memcpy(L,BL,sizeof L);
      int nk=2+rndi(12);
      for(int z=0;z<nk;z++){
        int r1=rndi(N),r2=rndi(N); while(r2==r1)r2=rndi(N);
        int kk=1+rndi(4); int S[N];
        for(int i=0;i<kk;i++){int c,dup;do{c=rndi(N);dup=0;for(int j=0;j<i;j++)if(S[j]==c)dup=1;}while(dup);S[i]=c;}
        apply(r1,r2,S,kk);
      }
      isotopy_rand();
    }
    recompute();
    if(tot>best){ best=tot; memcpy(BL,L,sizeof L); save(out); }
    if((double)(clock()-t0)/CLOCKS_PER_SEC>secs) break;
  }
  printf("best %d iters %lld\n",best,iters);
  return 0;
}
