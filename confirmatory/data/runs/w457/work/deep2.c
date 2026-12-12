#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178

static unsigned long long rs;
static inline unsigned long long nx(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline unsigned r32(void){ return (unsigned)(nx()>>32); }

static int a[N], C[N]; static long long E;
static int dc[N][N];
static long long A[N], B[N][N];
static int bestA[N]; static long long bestE;

static long long evalE(int*arr){
    long long e=0;
    for(int k=1;k<N;k++){ int c=0; for(int i=0;i<N-k;i++) c+=arr[i]*arr[i+k]; e+=(long long)c*c; }
    return e;
}
static void recalc(void){ for(int k=1;k<N;k++){int c=0;for(int i=0;i<N-k;i++)c+=a[i]*a[i+k];C[k]=c;} E=evalE(a); }
static void save(const char*fn){ FILE*f=fopen(fn,"w"); for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }

static void setup(void){
    for(int p=0;p<N;p++){
        int ap=a[p];
        for(int k=1;k<N;k++){
            int s=0; if(p-k>=0)s+=a[p-k]; if(p+k<N)s+=a[p+k];
            dc[p][k]=-2*ap*s;
        }
    }
    for(int p=0;p<N;p++){
        long long Aa=0;
        for(int k=1;k<N;k++) Aa += 2LL*C[k]*dc[p][k] + (long long)dc[p][k]*dc[p][k];
        A[p]=Aa;
    }
    for(int p=0;p<N;p++){
        for(int q=p+1;q<N;q++){
            long long b=0;
            const int*up=dc[p]; const int*uq=dc[q];
            for(int k=1;k<N;k++) b += (long long)up[k]*uq[k];
            B[p][q]=b;
        }
    }
}
static void applyMove(int*p,int*q,int*r){
    int ks[3]; int nk=0; ks[nk++]=*p; if(q&&*q>=0) ks[nk++]=*q; if(r&&*r>=0) ks[nk++]=*r;
    long long d=0;
    for(int i=0;i<nk;i++) d+=A[ks[i]];
    for(int i=0;i<nk;i++) for(int j=i+1;j<nk;j++) d+=2*B[ks[i]][ks[j]];
    for(int k=1;k<N;k++){ int t=0; for(int i=0;i<nk;i++) t+=dc[ks[i]][k]; C[k]+=t; }
    for(int i=0;i<nk;i++) a[ks[i]]=-a[ks[i]];
    E+=d;
}

/* one steepest-descent step over 1- and 2-flip moves; returns 1 if a move was applied */
static int step12(void){
    setup();
    long long bd=0; int bp=-1,bq=-1;
    for(int p=0;p<N;p++) if(A[p]<bd){ bd=A[p]; bp=p; bq=-1; }
    for(int p=0;p<N;p++){
        long long Ap=A[p];
        for(int q=p+1;q<N;q++){
            long long d=Ap+A[q]+2*B[p][q];
            if(d<bd){ bd=d; bp=p; bq=q; }
        }
    }
    if(bp<0) return 0;
    applyMove(&bp,&bq,0);
    return 1;
}
static int step123(void){
    setup();
    long long bd=0; int bp=-1,bq=-1,br=-1;
    for(int p=0;p<N;p++) if(A[p]<bd){ bd=A[p]; bp=p; bq=-1; }
    for(int p=0;p<N;p++){
        long long Ap=A[p];
        for(int q=p+1;q<N;q++){
            long long d=Ap+A[q]+2*B[p][q];
            if(d<bd){ bd=d; bp=p; bq=q; }
        }
    }
    if(bp>=0 && bq>=0){
        for(int p=0;p<N;p++){
            long long Ap=A[p];
            for(int q=p+1;q<N;q++){
                long long Apq=Ap+A[q]+2*B[p][q];
                if(Apq>=bd) continue;
                for(int r=q+1;r<N;r++){
                    long long d=Apq+A[r]+2*(B[p][r]+B[q][r]);
                    if(d<bd){ bd=d; bp=p; bq=q; br=r; }
                }
            }
        }
    }
    if(bp<0) return 0;
    applyMove(&bp,&bq,&br);
    return 1;
}

int main(int argc,char**argv){
    rs=88172645463325252ULL;
    if(argc>1) rs^=(unsigned long long)strtoull(argv[1],0,10)*0x9E3779B97F4A7C15ULL;
    double tlim=argc>2?atof(argv[2]):10.0;
    int kickmax=argc>3?atoi(argv[3]):6;
    int useTriples=argc>4?atoi(argv[4]):1;
    const char*out=argc>5?argv[5]:"deep_best.txt";
    FILE*f=fopen("constr_best.txt","rb"); int i=0,ch;
    while((ch=fgetc(f))!=EOF&&i<N){ if(ch=='+')bestA[i++]=1; else if(ch=='-')bestA[i++]=-1;} fclose(f);
    memcpy(a,bestA,sizeof(a)); recalc(); bestE=E;
    printf("seed E=%lld\n",bestE); fflush(stdout);
    clock_t t0=clock();
    /* first: pure descent from seed with triples */
    {
        memcpy(a,bestA,sizeof(a)); recalc();
        int guard=0;
        while(guard++<200){
            int mv = useTriples? step123() : step12();
            if(!mv) break;
            if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(bestA)); printf("descent bestE=%lld\n",bestE); fflush(stdout);}
        }
        printf("after descent E=%lld bestE=%lld\n",E,bestE); fflush(stdout);
        save(out);
    }
    long iters=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<tlim){
        memcpy(a,bestA,sizeof(a)); recalc();
        int kick=1+(int)(r32()%(unsigned)kickmax);
        for(int q=0;q<kick;q++){ int j=(int)(r32()%N); a[j]=-a[j]; }
        recalc();
        int guard=0;
        while(guard++<300){
            int mv = (useTriples && (r32()%8)==0)? step123() : step12();
            if(!mv) break;
            if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(bestA));
                printf("ILS bestE=%lld score=%lld it=%ld\n",bestE,15842000000LL/bestE,iters); fflush(stdout); save(out);}
        }
        iters++;
    }
    printf("FINAL bestE=%lld score=%lld ils=%ld\n",bestE,15842000000LL/bestE,iters);
    printf("DBG evalE(bestA)=%lld evalE(a)=%lld\n",evalE(bestA),evalE(a));
    save(out);
    return 0;
}
