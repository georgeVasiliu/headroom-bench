#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define K 10
int L[K][K], M[K][K];
long iL, cross;

static unsigned long long rs=0x9E3779B97F4A7C15ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int m){ return (int)(rnd()%(unsigned long long)m); }
static inline double rndd(void){ return (double)(rnd()>>11)*(1.0/9007199254740992.0); }

static inline int q2(const int*A,const int*B){
  int tau[K]; int vis[K]; int i;
  for(i=0;i<K;i++) tau[A[i]]=B[i];
  for(i=0;i<K;i++) vis[i]=0;
  int c2=0;
  for(i=0;i<K;i++) if(!vis[i]){ int len=0,y=i; while(!vis[y]){vis[y]=1;y=tau[y];len++;} if(len==2)c2++; }
  return c2;
}
long iLval(void){ long t=0; for(int r=0;r<K;r++)for(int s=r+1;s<K;s++) t+=q2(L[r],L[s]); return t; }
long crossval(void){ long t=0; for(int r=0;r<K;r++)for(int s=0;s<K;s++) t+=q2(L[r],M[s]); return t; }

void initL(void){ for(int r=0;r<K;r++)for(int c=0;c<K;c++) L[r][c]=(r+c)%K; }
void initM(void){ for(int r=0;r<K;r++)for(int c=0;c<K;c++) M[r][c]=(r+K-c)%K; }

static void shuffle(int*v,int n){ for(int i=n-1;i>0;i--){int j=ri(i+1);int t=v[i];v[i]=v[j];v[j]=t;} }

/* 2-row trade: rows a,b of square S; flip one cycle of quotient */
int domove(int S[K][K], double T){
  int r1=ri(K), r2=ri(K); if(r1==r2) return 0;
  /* quotient tau: tau[S[r1][c]] = S[r2][c] */
  int tau[K]; for(int c=0;c<K;c++) tau[S[r1][c]]=S[r2][c];
  /* find cycles */
  int vis[K]; for(int i=0;i<K;i++)vis[i]=0;
  int cyc[K][K], cyclen[K], ncy=0;
  for(int x=0;x<K;x++) if(!vis[x]){ int y=x,len=0; while(!vis[y]){vis[y]=1;cyc[ncy][len++]=y;y=tau[y];} cyclen[ncy++]=len; }
  int pick=ri(ncy);
  /* columns where symbol is in cycle: col of symbol a in row r1 */
  int colof[K]; for(int c=0;c<K;c++) colof[S[r1][c]]=c;
  int len=cyclen[pick];
  /* save old */
  int oldc[K];
  for(int i=0;i<len;i++){ int a=cyc[pick][i]; int c=colof[a]; oldc[i]=c; }
  for(int i=0;i<len;i++){ int a=cyc[pick][i]; int c=colof[a]; int b=tau[a]; S[r1][c]=b; S[r2][c]=a; }
  /* compute delta externally */
  return 1;
}

long total(void){ return iL+cross; }

int main(int argc,char**argv){
  double tlim = argc>1?atof(argv[1]):10.0;
  int seed = argc>2?atoi(argv[2]):1;
  rs^= (unsigned long long)seed*0x2545F4914F6CDD1DULL;
  initL(); initM();
  iL=iLval(); cross=crossval();
  long best=iL+cross; 
  int bestL[K][K],bestM[K][K]; memcpy(bestL,L,sizeof L); memcpy(bestM,M,sizeof M);
  fprintf(stderr,"start iL=%ld cross=%ld total=%ld\n",iL,cross,iL+cross);
  clock_t t0=clock();
  double T=0.8;
  long it=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tlim){
    it++;
    int which=ri(2);
    if(which==0){
      /* move in L */
      int r1=ri(K),r2=ri(K); if(r1==r2) continue;
      int tau[K]; for(int c=0;c<K;c++) tau[L[r1][c]]=L[r2][c];
      int vis[K]; for(int i=0;i<K;i++)vis[i]=0;
      int cyc[K][K],cylen[K],ncy=0;
      for(int x=0;x<K;x++) if(!vis[x]){ int y=x,len=0; while(!vis[y]){vis[y]=1;cyc[ncy][len++]=y;y=tau[y];} cylen[ncy++]=len; }
      int pick=ri(ncy), len=cylen[pick];
      int colof[K]; for(int c=0;c<K;c++) colof[L[r1][c]]=c;
      int save1[K],save2[K],cols[K];
      for(int i=0;i<len;i++){ int a=cyc[pick][i]; int c=colof[a]; cols[i]=c; save1[i]=L[r1][c]; save2[i]=L[r2][c]; }
      for(int i=0;i<len;i++){ int a=cyc[pick][i]; int c=cols[i]; int b=tau[a]; L[r1][c]=b; L[r2][c]=a; }
      long niL=0; for(int s=0;s<K;s++){ if(s!=r1) niL+=q2(L[r1],L[s]); if(s!=r2) niL+=q2(L[r2],L[s]); }
      long ncross=0; for(int s=0;s<K;s++){ ncross+=q2(L[r1],M[s]); ncross+=q2(L[r2],M[s]); }
      /* old */
      long oiL=0,ocross=0;
      for(int i=0;i<len;i++){ int c=cols[i]; L[r1][c]=save1[i]; L[r2][c]=save2[i]; }
      for(int s=0;s<K;s++){ if(s!=r1) oiL+=q2(L[r1],L[s]); if(s!=r2) oiL+=q2(L[r2],L[s]); }
      for(int s=0;s<K;s++){ ocross+=q2(L[r1],M[s]); ocross+=q2(L[r2],M[s]); }
      long d=(niL+ncross)-(oiL+ocross);
      if(d>0 || (T>0 && rndd()<exp((double)d/T))){
        for(int i=0;i<len;i++){ int c=cols[i]; L[r1][c]=save2[i]; L[r2][c]=save1[i]; }
        iL+= niL-oiL; cross+= ncross-ocross;
      }
    } else {
      int r1=ri(K),r2=ri(K); if(r1==r2) continue;
      int tau[K]; for(int c=0;c<K;c++) tau[M[r1][c]]=M[r2][c];
      int vis[K]; for(int i=0;i<K;i++)vis[i]=0;
      int cyc[K][K],cylen[K],ncy=0;
      for(int x=0;x<K;x++) if(!vis[x]){ int y=x,len=0; while(!vis[y]){vis[y]=1;cyc[ncy][len++]=y;y=tau[y];} cylen[ncy++]=len; }
      int pick=ri(ncy), len=cylen[pick];
      int colof[K]; for(int c=0;c<K;c++) colof[M[r1][c]]=c;
      int save1[K],save2[K],cols[K];
      for(int i=0;i<len;i++){ int a=cyc[pick][i]; int c=colof[a]; cols[i]=c; save1[i]=M[r1][c]; save2[i]=M[r2][c]; }
      for(int i=0;i<len;i++){ int a=cyc[pick][i]; int c=cols[i]; int b=tau[a]; M[r1][c]=b; M[r2][c]=a; }
      long ncross=0; for(int r=0;r<K;r++){ ncross+=q2(L[r],M[r1]); ncross+=q2(L[r],M[r2]); }
      for(int i=0;i<len;i++){ int c=cols[i]; M[r1][c]=save1[i]; M[r2][c]=save2[i]; }
      long ocross=0; for(int r=0;r<K;r++){ ocross+=q2(L[r],M[r1]); ocross+=q2(L[r],M[r2]); }
      long d=ncross-ocross;
      if(d>0 || (T>0 && rndd()<exp((double)d/T))){
        for(int i=0;i<len;i++){ int c=cols[i]; M[r1][c]=save2[i]; M[r2][c]=save1[i]; }
        cross+= ncross-ocross;
      }
    }
    if(iL+cross>best){ best=iL+cross; memcpy(bestL,L,sizeof L); memcpy(bestM,M,sizeof M);
      fprintf(stderr,"best %ld (iL=%ld cross=%ld) it=%ld t=%.1f\n",best,iL,cross,it,(double)(clock()-t0)/CLOCKS_PER_SEC);
      /* save 20x20 direct sum */
      int S[20][20];
      for(int r=0;r<20;r++)for(int c=0;c<20;c++){
        if(r<10&&c<10) S[r][c]=L[r][c];
        else if(r<10&&c>=10) S[r][c]=10+M[r][c-10];
        else if(r>=10&&c<10) S[r][c]=M[r-10][c];
        else S[r][c]=L[r-10][c-10];
      }
      FILE*f=fopen("/work/ds_best.txt","w");
      for(int r=0;r<20;r++){ for(int c=0;c<20;c++){ if(c)fputc(' ',f); fprintf(f,"%d",S[r][c]); } fputc('\n',f); }
      fclose(f);
      FILE*g=fopen("/work/ds_score.txt","w"); fprintf(g,"%ld\n",best); fclose(g);
    }
    if((it&65535)==0){ /* slight temperature schedule */
      T*=0.9999; if(T<0.15) T=0.15;
    }
  }
  fprintf(stderr,"end best=%ld it=%ld\n",best,it);
  return 0;
}
