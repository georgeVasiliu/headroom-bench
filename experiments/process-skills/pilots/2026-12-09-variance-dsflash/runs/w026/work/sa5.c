#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define NROW 31
#define NCOL 16
#define NT 560
int M[NROW][NCOL], bestM[NROW][NCOL], tr[NT][3];
unsigned char cnt[NT][27];
int d[NT], w[NT];
int score, bestScore;
int listLen[NCOL];
int lT[NCOL][105], lom[NCOL][105], lc1[NCOL][105], lm1[NCOL][105], lc2[NCOL][105], lm2[NCOL][105];
static inline double now_s(void){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline unsigned rnd(unsigned n){return (unsigned)((xr()>>11)%n);}
void buildtables(void){int t=0,i,j,l,c;
 for(i=0;i<NCOL;i++)for(j=i+1;j<NCOL;j++)for(l=j+1;l<NCOL;l++){tr[t][0]=i;tr[t][1]=j;tr[t][2]=l;t++;}
 for(c=0;c<NCOL;c++){listLen[c]=0;
  for(t=0;t<NT;t++){int pos=-1;for(int q=0;q<3;q++)if(tr[t][q]==c)pos=q; if(pos<0)continue;
   int k=listLen[c]++;lT[c][k]=t;int m[3]={9,3,1};lom[c][k]=m[pos];
   int o[2],oo=0;for(int q=0;q<3;q++)if(q!=pos)o[oo++]=tr[t][q];
   lc1[c][k]=o[0];lm1[c][k]=m[(o[0]==tr[t][0])?0:((o[0]==tr[t][1])?1:2)];
   lc2[c][k]=o[1];lm2[c][k]=m[(o[1]==tr[t][0])?0:((o[1]==tr[t][1])?1:2)];}}}
void writeout(const char*path,int MM[NROW][NCOL]){FILE*f=fopen(path,"w");
 for(int r=0;r<NROW;r++)for(int c=0;c<NCOL;c++)fprintf(f,"%d%c",MM[r][c],c==NCOL-1?'\n':' ');fclose(f);}
int recount(void){int t,r,s=0;
 for(t=0;t<NT;t++)memset(cnt[t],0,27);
 for(t=0;t<NT;t++){int i=tr[t][0],j=tr[t][1],l=tr[t][2];for(r=0;r<NROW;r++)cnt[t][9*M[r][i]+3*M[r][j]+M[r][l]]++;}
 for(t=0;t<NT;t++){int c=0;for(int p=0;p<27;p++)if(cnt[t][p])c++;d[t]=c;s+=c;} return s;}
int main(int argc,char**argv){
 double tlimit=atof(argv[1]); int seed=atoi(argv[2]);
 double T0=argc>3?atof(argv[3]):1.0; long long epm=argc>4?atoll(argv[4]):20000;
 double cool=argc>5?atof(argv[5]):0.97; int wmode=argc>6?atoi(argv[6]):1;
 rs^=(unsigned long long)seed*2654435761ULL+99; for(int i=0;i<1000;i++)xr();
 buildtables();
 for(int r=0;r<NROW;r++)for(int c=0;c<NCOL;c++)M[r][c]=rnd(3);
 score=recount(); memcpy(bestM,M,sizeof(M)); bestScore=score;
 for(int t=0;t<NT;t++) w[t]=1;
 double t0=now_s(), T=T0; long long it=0; int lastReport=-1;
 double expthr[256];
 while(1){
  if((it&1023)==0){double el=now_s()-t0; if(el>tlimit)break;
    if((int)el!=lastReport){lastReport=(int)el;fprintf(stderr,"t=%d it=%lld best=%d\n",lastReport,it,bestScore);}}
  for(int dd=0;dd<200;dd++) expthr[dd]=exp(-(double)dd/T);
  for(long long q=0;q<epm;q++){
   int r=rnd(NROW),c=rnd(NCOL),old=M[r][c];
   int wv=rnd(3); if(wv==old) wv=(wv+1+rnd(2))%3;
   int delta=0,len=listLen[c];
   for(int k=0;k<len;k++){int t=lT[c][k];
    int p=old*lom[c][k]+M[r][lc1[c][k]]*lm1[c][k]+M[r][lc2[c][k]]*lm2[c][k];
    int p2=p+(wv-old)*lom[c][k];
    if(--cnt[t][p]==0){delta-=w[t];d[t]--;}
    if(cnt[t][p2]++==0){delta+=w[t];d[t]++;}}
   int acc;
   if(delta>=0)acc=1; else {int ad=-delta; if(ad>199)ad=199;
     double u=(double)(xr()>>11)*(1.0/9007199254740992.0); acc=u<expthr[ad];}
   if(acc){M[r][c]=wv;}
   else {int cur=M[r][c];
     for(int k=0;k<len;k++){int t=lT[c][k];
      int p=old*lom[c][k]+M[r][lc1[c][k]]*lm1[c][k]+M[r][lc2[c][k]]*lm2[c][k];
      int p2=p+(cur-old)*lom[c][k];
      if(cnt[t][p]++==0)d[t]++; if(--cnt[t][p2]==0)d[t]--;}
     M[r][c]=old;}
   it++;
  }
  /* weight update */
  int s=0; for(int t=0;t<NT;t++){ s+=d[t]; if(wmode&&d[t]<27&&w[t]<40) w[t]++; }
  if(s>bestScore){bestScore=s;memcpy(bestM,M,sizeof(M));writeout("/work/bestw.txt",bestM);}
  T*=cool; if(T<0.3*T0) T=T0;
 }
 writeout("/work/bestw.txt",bestM);
 fprintf(stderr,"FINAL it=%lld best=%d\n",it,bestScore);
 printf("BEST %d\n",bestScore); return 0;}
