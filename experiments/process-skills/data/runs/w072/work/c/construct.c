#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define NB 47
typedef unsigned long long u64;
typedef struct { int dx[7], dy[7]; } Pat;
static Pat pat[64]; static int npat;
static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int cmp2(const void*a,const void*b){const int*p=a,*q=b; if(p[0]!=q[0])return p[0]-q[0]; return p[1]-q[1];}
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }

void genPat(){
  int cur2[7][2], tmp[7][2]; int seen[8][7][2]; int nseen=0;
  for(int i=0;i<7;i++){cur2[i][0]=base[i][0];cur2[i][1]=base[i][1];}
  for(int r=0;r<4;r++){
    for(int refl=0;refl<2;refl++){
      int c2[7][2];
      for(int i=0;i<7;i++){ int x=cur2[i][0], y=cur2[i][1]; if(refl) x=-x; c2[i][0]=x;c2[i][1]=y; }
      int mx=1000,my=1000;
      for(int i=0;i<7;i++){ if(c2[i][0]<mx)mx=c2[i][0]; if(c2[i][1]<my)my=c2[i][1]; }
      for(int i=0;i<7;i++){c2[i][0]-=mx;c2[i][1]-=my;}
      qsort(c2,7,sizeof(c2[0]),cmp2);
      int dup=0;
      for(int s=0;s<nseen;s++){ int eq=1; for(int i=0;i<7;i++) if(seen[s][i][0]!=c2[i][0]||seen[s][i][1]!=c2[i][1]){eq=0;break;} if(eq){dup=1;break;} }
      if(!dup){ for(int i=0;i<7;i++){seen[nseen][i][0]=c2[i][0];seen[nseen][i][1]=c2[i][1];} nseen++; }
    }
    for(int i=0;i<7;i++){ tmp[i][0]=cur2[i][1]; tmp[i][1]=-cur2[i][0]; }
    for(int i=0;i<7;i++){ cur2[i][0]=tmp[i][0];cur2[i][1]=tmp[i][1]; }
  }
  npat=0;
  for(int s=0;s<nseen;s++) for(int k=0;k<7;k++){
      int ax=seen[s][k][0], ay=seen[s][k][1]; Pat p; int ok=1;
      for(int i=0;i<7;i++){ p.dx[i]=seen[s][i][0]-ax; p.dy[i]=seen[s][i][1]-ay; }
      for(int q=0;q<npat;q++){ int eq=1; for(int i=0;i<7;i++) if(pat[q].dx[i]!=p.dx[i]||pat[q].dy[i]!=p.dy[i]){eq=0;break;} if(eq){ok=0;break;} }
      if(ok) pat[npat++]=p;
  }
}
static int PX,PY; static u64 tg[64]; static u64 TFULL;
static int tsol[64][14]; static int tfound;
static int tdfs(int depth){
  if(tfound) return 1;
  int y=-1,x=-1;
  for(int yy=0;yy<PY;yy++){ if(tg[yy]!=TFULL){y=yy;x=__builtin_ctzll(~tg[yy]);break;} }
  if(y<0){ tfound=1; return 1; }
  for(int p=0;p<npat;p++){
    int ok=1; int cx[7],cy[7];
    for(int i=0;i<7;i++){ cx[i]=((x+pat[p].dx[i])%PX+PX)%PX; cy[i]=((y+pat[p].dy[i])%PY+PY)%PY;
      if(tg[cy[i]]>>cx[i]&1ULL){ok=0;break;} }
    if(!ok) continue;
    for(int i=0;i<7;i++){ tg[cy[i]]|=1ULL<<cx[i]; tsol[depth][2*i]=cx[i]; tsol[depth][2*i+1]=cy[i]; }
    if(tdfs(depth+1)) return 1;
    for(int i=0;i<7;i++) tg[cy[i]]&=~(1ULL<<cx[i]);
  }
  return 0;
}
static u64 occ[NB];
static int sol[340][14]; static int nsol;
static int best[340][14]; static int nbest; static int bestCnt;
static u64 bestOcc[NB];
static inline int fits(int x,int y,int p){
  for(int i=0;i<7;i++){ int cx=x+pat[p].dx[i], cy=y+pat[p].dy[i];
    if((unsigned)cx>=NB||(unsigned)cy>=NB) return 0;
    if(occ[cy]>>cx&1ULL) return 0; }
  return 1;
}
static void put(int *d,int x,int y,int p){
  for(int i=0;i<7;i++){ int cx=x+pat[p].dx[i], cy=y+pat[p].dy[i]; occ[cy]|=1ULL<<cx; d[2*i]=cx; d[2*i+1]=cy; }
}
static void writeSol(const char*path,int s[][14],int n){
  FILE*f=fopen(path,"w");
  for(int i=0;i<n;i++){ for(int j=0;j<7;j++) fprintf(f,"%d %d ",s[i][2*j],s[i][2*j+1]); fprintf(f,"\n"); }
  fclose(f);
}
static int T[14][14];
static int pp[400][14]; static int npp;
static int bestpp[400][14]; static int nbestpp;
int main(int argc,char**argv){
  genPat();
  double tlim = argc>1? atof(argv[1]) : 5.0;
  if(argc>2) rs^=(unsigned long long)atoll(argv[2])*2654435761ULL;
  clock_t t0=clock();
  PX=7; PY=14; TFULL=(1ULL<<PX)-1; memset(tg,0,sizeof(tg)); tfound=0;
  if(!tdfs(0)){ fprintf(stderr,"torus fail\n"); return 1; }
  for(int k=0;k<14;k++){
    int x0=tsol[k][0], y0=tsol[k][1];
    for(int m=0;m<7;m++){
      int cx=tsol[k][2*m], cy=tsol[k][2*m+1];
      while(cx-x0>2) cx-=PX; while(x0-cx>2) cx+=PX;
      while(cy-y0>2) cy-=PY; while(y0-cy>2) cy+=PY;
      tsol[k][2*m]=cx; tsol[k][2*m+1]=cy;
    }
  }
  for(int i=0;i<14;i++) for(int j=0;j<14;j++) T[i][j]=tsol[i][j];
  int bestPhaseCnt=-1;
  for(int a=0;a<PX;a++) for(int b=0;b<PY;b++){
    memset(occ,0,sizeof(occ)); npp=0; int cnt=0;
    for(int i=-2;i<=9;i++) for(int j=-2;j<=6;j++){
      int ok=1;
      for(int k=0;k<14&&ok;k++) for(int m=0;m<7;m++){
        int cx=T[k][2*m]+PX*i+a, cy=T[k][2*m+1]+PY*j+b;
        if((unsigned)cx>=NB||(unsigned)cy>=NB){ok=0;break;}
        if(occ[cy]>>cx&1ULL){ok=0;break;}
      }
      if(!ok) continue;
      for(int k=0;k<14;k++){
        for(int m=0;m<7;m++){ int cx=T[k][2*m]+PX*i+a, cy=T[k][2*m+1]+PY*j+b; occ[cy]|=1ULL<<cx; pp[npp][2*m]=cx; pp[npp][2*m+1]=cy; }
        npp++;
      }
      cnt+=14;
    }
    if(cnt>bestPhaseCnt){ bestPhaseCnt=cnt; memcpy(bestOcc,occ,sizeof(occ)); nbestpp=npp; memcpy(bestpp,pp,sizeof(pp[0])*npp); }
  }
  fprintf(stderr,"best phase periodic pieces=%d\n",bestPhaseCnt);
  int iter=0; nbest=0; int bestExtra=0;
  while(1){
    iter++;
    memcpy(occ,bestOcc,sizeof(occ)); nsol=0;
    if(iter%8==0){
    for(;;){
      int bx=-1,by=-1,bno=1000,bp=-1;
      for(int y=0;y<NB;y++)for(int x=0;x<NB;x++){
        if(occ[y]>>x&1ULL) continue;
        int cnt=0,last=-1;
        for(int p=0;p<npat;p++) if(fits(x,y,p)){cnt++; if(rnd()%(unsigned)cnt==0) last=p;}
        if(cnt>0&&cnt<bno){ bno=cnt; bx=x; by=y; bp=last; if(cnt==1) goto found; }
      }
      found:
      if(bx<0) break;
      put(sol[nsol],bx,by,bp); nsol++;
    }
    } else {
      for(int y=0;y<NB;y++)for(int x=0;x<NB;x++){
        if(occ[y]>>x&1ULL) continue;
        int order[64],no=0;
        for(int p=0;p<npat;p++) if(fits(x,y,p)) order[no++]=p;
        if(no==0) continue;
        int p=order[rndi(no)];
        put(sol[nsol],x,y,p); nsol++;
      }
    }
    int tot=bestPhaseCnt+nsol;
    if(tot>nbest){ nbest=tot; bestExtra=nsol; memcpy(best,sol,sizeof(sol[0])*nsol);
      fprintf(stderr,"[%.2fs] total=%d (periodic %d + extra %d)\n",(double)(clock()-t0)/CLOCKS_PER_SEC,tot,bestPhaseCnt,nsol);
      FILE*f=fopen("/work/solution.txt","w");
      for(int i2=0;i2<nbestpp;i2++){ for(int j2=0;j2<7;j2++) fprintf(f,"%d %d ",bestpp[i2][2*j2],bestpp[i2][2*j2+1]); fprintf(f,"\n"); }
      for(int i2=0;i2<bestExtra;i2++){ for(int j2=0;j2<7;j2++) fprintf(f,"%d %d ",best[i2][2*j2],best[i2][2*j2+1]); fprintf(f,"\n"); }
      fclose(f);
    }
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tlim) break;
  }
  fprintf(stderr,"iters=%d best total=%d\n",iter,nbest);
  return 0;
}
