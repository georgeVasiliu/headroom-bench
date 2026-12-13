#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <immintrin.h>

#define MAXN 200
#define OFF 512
#define BUFSZ 2048

static int n = 178;
static int KPAD;
static int16_t b[BUFSZ];
static int16_t r[BUFSZ];
static int16_t Cc[512];
static signed char a[MAXN];
static int best_E = 1 << 30;
static signed char best_a[MAXN];
static unsigned long long rs = 88172645463325252ULL;
static const char *OUT;

static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr()%(unsigned)m); }

static inline int hsum(__m256i v){
    __m128i lo = _mm256_castsi256_si128(v);
    __m128i hi = _mm256_extracti128_si256(v,1);
    __m128i s = _mm_add_epi32(lo,hi);
    s = _mm_add_epi32(s, _mm_shuffle_epi32(s, _MM_SHUFFLE(1,0,3,2)));
    s = _mm_add_epi32(s, _mm_shuffle_epi32(s, _MM_SHUFFLE(2,3,0,1)));
    return _mm_cvtsi128_si32(s);
}

static void computeC(void){
    for(int k=1;k<n;k++){ int c=0; for(int i=0;i+k<n;i++) c+=a[i]*a[i+k]; Cc[k-1]=(int16_t)c; }
    for(int k=n-1;k<KPAD;k++) Cc[k]=0;
}
static int energy(void){ int E=0; for(int k=1;k<n;k++) E+=Cc[k-1]*Cc[k-1]; return E; }

static void do_flip(int j){
    int aj = b[OFF+j];
    for(int k=1;k<n;k++) Cc[k-1] = (int16_t)(Cc[k-1] - 2*aj*(b[OFF+j+k]+b[OFF+j-k]));
    a[j] = (signed char)(-aj);
    b[OFF+j] = (int16_t)(-aj);
    r[OFF+(n-1-j)] = (int16_t)(-aj);
}

static inline int delta_one(int i){
    const int16_t *xp = b + OFF + i + 1;
    const int16_t *yp = r + OFF + (n - i);
    __m256i a1=_mm256_setzero_si256(), a2=_mm256_setzero_si256();
    for(int k=0;k<KPAD;k+=16){
        __m256i x=_mm256_loadu_si256((const __m256i*)(xp+k));
        __m256i y=_mm256_loadu_si256((const __m256i*)(yp+k));
        __m256i s=_mm256_add_epi16(x,y);
        __m256i c=_mm256_loadu_si256((const __m256i*)(Cc+k));
        a1=_mm256_add_epi32(a1,_mm256_madd_epi16(s,s));
        a2=_mm256_add_epi32(a2,_mm256_madd_epi16(s,c));
    }
    int t=hsum(a1), v=hsum(a2);
    int ai=b[OFF+i];
    return 4*(t-ai*v);
}

static void deltas(int *dout){
    for(int i=0;i<n;i++) dout[i]=delta_one(i);
}

static void savebest(void){
    FILE *f=fopen(OUT,"w");
    for(int i=0;i<n;i++) fputc(best_a[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}

static void setseq(const signed char *s){
    memset(b,0,sizeof(b)); memset(r,0,sizeof(r));
    for(int i=0;i<n;i++){ a[i]=s[i]; b[OFF+i]=s[i]; r[OFF+(n-1-i)]=s[i]; }
}

/* ---- simulated annealing ---- */
static float expneg[4096];
static void build_table(double T){
    for(int j=0;j<4096;j++) expneg[j]=(float)exp(-4.0*j/T);
}
static void sa_run(long long moves, double T0, double T1, double tfrac){
    /* tfrac: fraction of moves for cooling (then stay at T1) */
    long long t=0;
    int E=energy();
    long long cool=(long long)(moves*tfrac);
    double T=T0;
    build_table(T);
    long long nextbuild=1;
    long long per = cool/2000; if(per<1) per=1;
    while(t<moves){
        t++;
        if(t<=cool && t>=nextbuild){
            T = T0*pow(T1/T0, (double)t/(double)cool);
            build_table(T);
            nextbuild = t + per;
        }
        int i=rnd(n);
        int d=delta_one(i);
        int acc=0;
        if(d<=0) acc=1;
        else { int idx=d/4; if(idx<4096 && (double)expneg[idx]*4294967296.0 > (double)(xr()&0xffffffffULL)) acc=1; }
        if(acc){
            do_flip(i);
            E+=d;
            if(E<best_E){ best_E=E; memcpy(best_a,a,n); savebest(); }
        }
    }
}

int main(int argc,char**argv){
    /* iters tlo thi seed outfile stall n perturb */
    long long iters=atoll(argv[1]);
    int tlo=atoi(argv[2]), thi=atoi(argv[3]);
    rs ^= (unsigned long long)atoll(argv[4])*2654435761ULL+12345ULL;
    OUT=argv[5];
    long long stall_lim = atoll(argv[6]);
    n=atoi(argv[7]);
    int pert=atoi(argv[8]);
    int mode=argc>9?atoi(argv[9]):0;
    double T0=argc>10?atof(argv[10]):100.0, T1=argc>11?atof(argv[11]):0.5, tf=argc>12?atof(argv[12]):0.5;
    int KP=n-1; KPAD=((KP+15)/16)*16;
    { FILE *f=fopen(OUT,"r");
      if(f){ char buf[4096]; size_t got=fread(buf,1,sizeof(buf)-1,f); fclose(f);
        int cnt=0; signed char tmp[MAXN];
        for(size_t q=0;q<got;q++){ if(buf[q]=='+') tmp[cnt++]=1; else if(buf[q]=='-') tmp[cnt++]=-1; }
        if(cnt==n){ memcpy(best_a,tmp,n); setseq(best_a); computeC(); best_E=energy();
          fprintf(stderr,"loaded E=%d\n",best_E); } } }
    int d[MAXN], tabu[MAXN];
    long long total=0; int restarts=0;
    double t0=(double)clock()/CLOCKS_PER_SEC;
    if(mode==1){
        if(best_E>1<<29){
            for(int i=0;i<n;i++) a[i]=(xr()&1)?1:-1;
            setseq(a); computeC();
            best_E=energy(); memcpy(best_a,a,n);
        } else { memcpy(a,best_a,n); setseq(a); computeC(); }
        sa_run(iters,T0,T1,tf);
        double t1=(double)clock()/CLOCKS_PER_SEC;
        fprintf(stderr,"SA best_E=%d time=%.2f\n",best_E,t1-t0);
        savebest(); return 0;
    }
    while(total<iters){
        if(restarts==0 || best_E>1<<29){
            for(int i=0;i<n;i++) a[i]=(xr()&1)?1:-1;
        } else {
            memcpy(a,best_a,n);
            int p = 1 + rnd(pert);
            for(int q=0;q<p;q++){ int p2=rnd(n); a[p2]=(signed char)-a[p2]; }
        }
        setseq(a); computeC();
        int E=energy();
        restarts++;
        memset(tabu,0,sizeof(tabu));
        long long it=0, stall=0;
        while(total<iters){
            it++; total++;
            deltas(d);
            int bi=-1,bd=1<<30,cnt=0;
            for(int i=0;i<n;i++){
                if(tabu[i]>it && !(E+d[i]<best_E)) continue;
                if(d[i]<bd){ bd=d[i]; bi=i; cnt=1; }
                else if(d[i]==bd){ cnt++; if(rnd(cnt)==0) bi=i; }
            }
            if(bi<0){ memset(tabu,0,sizeof(tabu)); continue; }
            do_flip(bi);
            E+=bd;
            tabu[bi]=(int)(it+tlo+rnd(thi-tlo+1));
            if(E<best_E){ best_E=E; memcpy(best_a,a,n); savebest(); stall=0; if(getenv("VERB")) fprintf(stderr,"  it=%lld E=%d\n",total,best_E); }
            else if(++stall>stall_lim) break;
        }
    }
    double t1=(double)clock()/CLOCKS_PER_SEC;
    fprintf(stderr,"best_E=%d iters=%lld restarts=%d time=%.2f rate=%.0f/s\n",best_E,total,restarts,t1-t0,total/(t1-t0));
    savebest();
    return 0;
}
