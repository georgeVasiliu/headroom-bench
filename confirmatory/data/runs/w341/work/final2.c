#ifndef N
#define N 178
#endif
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <immintrin.h>
#define W (2*N-1)
#define WP (((W+15)/16)*16)
static short A2[3*N+32]; static short C[N]; static short AD[2*N]; static short KX[WP+16];
static long long E;
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rint_(int m){ return (int)((rnd()>>11)%(unsigned)m); }
static inline int gv(int i){ return (i>=0&&i<N)?A2[N+i]:0; }
static long long bruteE(const short*a){int i,k;long long e=0;for(k=1;k<N;k++){int c=0;for(i=0;i+k<N;i++)c+=a[i]*a[i+k];e+=(long long)c*c;}return e;}
static void loadA(const short*a){int i,k,t,u;for(i=0;i<3*N+32;i++)A2[i]=0;for(i=0;i<N;i++)A2[N+i]=a[i];
 for(k=1;k<N;k++){int c=0;for(i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=(short)c;}
 for(t=0;t<=2*N-2;t++){int s=0;for(u=0;u<N;u++){int v=t-u;if(v>=0&&v<N)s+=a[u]*a[v];}AD[t]=(short)s;}
 {long long e=0;for(k=1;k<N;k++)e+=(long long)C[k]*C[k];E=e;}}
static inline void computeDeltas(int*dE){int j,m;
 KX[N-1]=0; for(m=0;m<N-1;m++){KX[m]=C[N-1-m];KX[2*N-2-m]=C[N-1-m];} for(m=W;m<WP;m++)KX[m]=0;
 for(j=0;j<N;j++){const short*w=A2+j+1;__m256i acc=_mm256_setzero_si256();
  for(m=0;m<WP;m+=16){acc=_mm256_add_epi32(acc,_mm256_madd_epi16(_mm256_loadu_si256((const __m256i*)(KX+m)),_mm256_loadu_si256((const __m256i*)(w+m))));}
  __m128i lo=_mm256_castsi256_si128(acc),hi=_mm256_extracti128_si256(acc,1);__m128i s=_mm_add_epi32(lo,hi);s=_mm_hadd_epi32(s,s);s=_mm_hadd_epi32(s,s);
  int sv=_mm_cvtsi128_si32(s);int G=N-2+AD[2*j];int aj=A2[N+j];dE[j]=-4*aj*sv+4*G;}}
static inline void af(int p){int k,t,ap=A2[N+p];for(k=1;k<N;k++)C[k]-=2*ap*(short)(gv(p+k)+gv(p-k));
 for(t=p;t<=p+N-1&&t<=2*N-2;t++){if(t==2*p)continue;AD[t]-=(short)(4*ap*gv(t-p));}A2[N+p]=-ap;}
int main(int argc,char**argv){ const char*OUT=argc>7?argv[7]:"best.txt";
  double tl=atof(argv[1]); rs=strtoull(argv[2],0,10); if(!rs)rs=99;
  long long STALL=atoll(argv[3]); int TMIN=atoi(argv[4]),TMAX=atoi(argv[5]); int KICK=atoi(argv[6]);
  clock_t t0=clock(); double lastw=0;
  long long bestE=1LL<<40; short bestA[N],cur[N];
  long long iters=0,runs=0; int i; int dE[N],tabu[N];
  for(i=0;i<N;i++) cur[i]=(short)((rnd()&1)?1:-1);
  memcpy(bestA,cur,sizeof(cur)); bestE=bruteE(cur); loadA(cur);
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tl) break;
    if(runs>0){
      if(KICK==0){ for(i=0;i<N;i++) cur[i]=(short)((rnd()&1)?1:-1); }
      else { memcpy(cur,bestA,sizeof(cur)); for(i=0;i<KICK;i++){int q=rint_(N); cur[q]=(short)-cur[q];} }
      loadA(cur);
    }
    for(i=0;i<N;i++) tabu[i]=0;
    long long it=0,stall=0;
    long long thisStall = STALL>0? STALL : (40000LL<<(rnd()%4));
    while(stall<thisStall){
      computeDeltas(dE);
      int bd=1<<30,bj=-1;
      for(i=0;i<N;i++){
        if(tabu[i]>it && E+dE[i]>=bestE) continue;
        if(dE[i]<bd){bd=dE[i];bj=i;}
        else if(dE[i]==bd && bj>=0 && (rnd()&1)) bj=i;
      }
      if(bj<0){bj=rint_(N);bd=dE[bj];}
      af(bj); E+=bd; tabu[bj]=it+TMIN+rint_(TMAX-TMIN+1); it++; iters++;
      if(E<bestE){ bestE=E; for(i=0;i<N;i++) bestA[i]=A2[N+i]; stall=0;
        double el2=(double)(clock()-t0)/CLOCKS_PER_SEC;
        if(el2-lastw>0.2){ lastw=el2;
          long long chk=bruteE(bestA);
          FILE*f=fopen(OUT,"w"); for(i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
          fprintf(stderr,"E=%lld (chk %lld) iter=%lld runs=%lld t=%.1f\n",bestE,chk,iters,runs,el2);
        }
      } else stall++;
      if(((iters&1023)==0) && ((double)(clock()-t0)/CLOCKS_PER_SEC>tl)) break;
    }
    runs++;
  }
  { long long chk=bruteE(bestA); FILE*f=fopen(OUT,"w"); for(i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
    fprintf(stderr,"FINAL E=%lld chk=%lld iters=%lld runs=%lld\n",bestE,chk,iters,runs); }
  return 0;
}
