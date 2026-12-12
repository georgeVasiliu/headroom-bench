#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <emmintrin.h>

#define N 178
#define N1 (N-1)          /* 177 */
#define PADN 400
static int n=N;
static int a[N];
static int c[N];
static long long E;
static int bestA[N];
static long long bestE;
static long long itersTotal=0;
static int16_t af[PADN], rvp[PADN], cv[256];

static inline double rnd01(void){ return (double)rand()/((double)RAND_MAX+1.0); }
static inline int rndi(int m){ return (int)(rnd01()*m); }
static double cpu_now(void){ return (double)clock()/CLOCKS_PER_SEC; }

static void save_best(const char*out){
    FILE *f=fopen(out,"w");
    for(int i=0;i<n;i++) fputc(a[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static void rebuild_aux(void){
    for(int i=0;i<PADN;i++){ af[i]=0; rvp[i]=0; }
    for(int i=0;i<n;i++){ af[i]=(int16_t)a[i]; rvp[n-1-i]=(int16_t)a[i]; }
    for(int k=1;k<n;k++) cv[k-1]=(int16_t)c[k];
    for(int k=n-1;k<256;k++) cv[k]=0;
}
static void recompute(void){
    E=0;
    for(int k=1;k<n;k++){ int s=0; for(int i=0;i+k<n;i++) s+=a[i]*a[i+k]; c[k]=s; E+=(long long)s*s; }
    rebuild_aux();
}
static inline int hsum(__m128i v){
    int32_t t[4]; _mm_storeu_si128((__m128i*)t,v); return t[0]+t[1]+t[2]+t[3];
}
static inline long long delta_of(int j){
    const int16_t *p1 = af + j + 1;
    const int16_t *p2 = rvp + (n - j);
    __m128i s1a=_mm_setzero_si128(), s1b=_mm_setzero_si128(), sc=_mm_setzero_si128();
    for(int k=0;k<N1;k+=8){
        __m128i cc=_mm_loadu_si128((const __m128i*)(cv+k));
        __m128i x=_mm_loadu_si128((const __m128i*)(p1+k));
        __m128i y=_mm_loadu_si128((const __m128i*)(p2+k));
        s1a=_mm_add_epi32(s1a,_mm_madd_epi16(cc,x));
        s1b=_mm_add_epi32(s1b,_mm_madd_epi16(cc,y));
        sc =_mm_add_epi32(sc, _mm_madd_epi16(x,y));
    }
    int s1=hsum(s1a)+hsum(s1b);
    int corr=hsum(sc);
    return -4LL*a[j]*s1 + 4LL*N1 + 8LL*corr;
}
/* brute force delta for verification */
static long long delta_brute(int j){
    long long s=0;
    for(int k=1;k<n;k++){
        int x=0; if(j+k<n)x+=a[j+k]; if(j-k>=0)x+=a[j-k];
        int d=-2*a[j]*x;
        s+=2LL*c[k]*d+(long long)d*d;
    }
    return s;
}
static void apply_flip(int j){
    int aj=a[j];
    for(int k=1;k<n;k++){
        int x=0; if(j+k<n)x+=a[j+k]; if(j-k>=0)x+=a[j-k];
        c[k] += -2*aj*x;
    }
    a[j]=-a[j];
    E=0; for(int k=1;k<n;k++) E+=(long long)c[k]*c[k];
    rebuild_aux();
}

static long long tabu_run(long long maxIter,long long stallIters,int t1,int t2,double deadline,int*stopFlag){
    static long long delta[N]; static int tabu[N];
    for(int i=0;i<n;i++) tabu[i]=0;
    long long locBest=E; int locA[N]; memcpy(locA,a,sizeof(int)*n);
    long long lastImp=0,it=0;
    while(it<maxIter){
        if((it&63)==0 && cpu_now()>deadline){*stopFlag=1;break;}
        for(int j=0;j<n;j++) delta[j]=delta_of(j);
        int bj=-1; long long bd=0; int nt=0;
        for(int j=0;j<n;j++){
            if(!((tabu[j]<=it)||(E+delta[j]<bestE))) continue;
            if(bj<0||delta[j]<bd){bd=delta[j];bj=j;nt=1;}
            else if(delta[j]==bd){ nt++; if(rndi(nt)==0) bj=j; }
        }
        if(bj<0) bj=rndi(n);
        apply_flip(bj);
        tabu[bj]=it+t1+rndi(t2);
        it++;
        if(E<locBest){locBest=E;memcpy(locA,a,sizeof(int)*n);lastImp=it;
            if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(int)*n);save_best("/work/best.txt");
                if(getenv("TRACE")) fprintf(stderr,"  it=%lld E=%lld\n",it,E);}
        }
        if(stallIters>0 && it-lastImp>stallIters) break;
    }
    itersTotal+=it;
    memcpy(a,locA,sizeof(int)*n); recompute();
    return locBest;
}

int main(int argc,char**argv){
    double tlimit=argc>1?atof(argv[1]):10.0;
    int mode=argc>2?atoi(argv[2]):0;
    unsigned seed=argc>3?(unsigned)atoi(argv[3]):1u;
    int p1=argc>4?atoi(argv[4]):20;
    int p2=argc>5?atoi(argv[5]):20;
    int popsize=argc>6?atoi(argv[6]):20;
    long long stall=argc>7?atoll(argv[7]):2000;
    const char*out=argc>8?argv[8]:"/work/best.txt";
    srand(seed);
    double t0=cpu_now();
    for(int i=0;i<n;i++) a[i]=(rand()&1)?1:-1;
    if(argc>9){
        FILE*f=fopen(argv[9],"r"); int ch,idx=0;
        while((ch=fgetc(f))!=EOF && idx<n){ if(ch=='+')a[idx++]=1; else if(ch=='-')a[idx++]=-1; }
        fclose(f);
    }
    recompute();
    bestE=E; memcpy(bestA,a,sizeof(int)*n);
    int stop=0;
    if(mode==0){
        long long runs=0;
        int firstrun=1;
        while(!stop){
            if(!(firstrun && argc>9)){ for(int i=0;i<n;i++) a[i]=(rand()&1)?1:-1; }
            firstrun=0;
            recompute();
            tabu_run(1LL<<40,stall,p1,p2,t0+tlimit,&stop);
            for(int r=0;r<4&&!stop;r++){
                memcpy(a,bestA,sizeof(int)*n); recompute();
                int k=2+rndi(6);
                for(int q=0;q<k;q++){int j=rndi(n); a[j]=-a[j];}
                recompute();
                tabu_run(1LL<<40,stall,p1,p2,t0+tlimit,&stop);
            }
            runs++;
        }
        printf("runs=%lld ",runs);
    } else if(mode==1){
        int P=popsize;
        int (*pop)[N]=malloc(sizeof(int)*N*P);
        long long *pe=malloc(sizeof(long long)*P);
        int cnt=0;
        for(int i=0;i<P&&!stop;i++){
            for(int j=0;j<n;j++) a[j]=(rand()&1)?1:-1;
            recompute();
            tabu_run(1LL<<40,stall,p1,p2,t0+tlimit,&stop);
            memcpy(pop[cnt],a,sizeof(int)*n); pe[cnt]=E; cnt++;
        }
        P=cnt;
        for(int i=0;i<P;i++)for(int j=i+1;j<P;j++) if(pe[j]<pe[i]){long long t=pe[i];pe[i]=pe[j];pe[j]=t;for(int q=0;q<n;q++){int x=pop[i][q];pop[i][q]=pop[j][q];pop[j][q]=x;}}
        while(!stop){
            int i1=rndi(P),i2=rndi(P); if(pe[i2]<pe[i1])i1=i2;
            int i3=rndi(P),i4=rndi(P); if(pe[i4]<pe[i3])i3=i4;
            for(int j=0;j<n;j++){
                if(pop[i1][j]==pop[i3][j]) a[j]=pop[i1][j];
                else a[j]=(rand()&1)?1:-1;
            }
            if(rnd01()<0.5){int m=1+rndi(4);for(int q=0;q<m;q++){int j=rndi(n);a[j]=-a[j];}}
            recompute();
            tabu_run(1LL<<40,stall,p1,p2,t0+tlimit,&stop);
            if(E<pe[P-1]){
                memcpy(pop[P-1],a,sizeof(int)*n); pe[P-1]=E;
                for(int i=P-1;i>0&&pe[i]<pe[i-1];i--){long long t=pe[i];pe[i]=pe[i-1];pe[i-1]=t;for(int q=0;q<n;q++){int x=pop[i][q];pop[i][q]=pop[i-1][q];pop[i-1][q]=x;}}
            }
        }
        printf("pop0=%lld ",pe[0]);
    }
    double el=cpu_now()-t0;
    printf("bestE=%lld score=%lld iters=%lld rate=%.0f/s time=%.1f\n",bestE,15842000000LL/bestE,itersTotal,itersTotal/(el>0?el:1),el);
    memcpy(a,bestA,sizeof(int)*n); recompute(); save_best(out);
    return 0;
}
