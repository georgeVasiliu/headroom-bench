// LABS n=178 : ILS (kick+descent) and tabu modes, O(n) incremental updates
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <limits.h>

#define N 178
static int8_t a[N+2];
static int C[N];
static int R[2*N+2];
static int P[N+1];
static int newP[N+1];
static int tabu[N+1];
static int8_t bestSeq[N+1];
static int bestE = INT_MAX;
static int curE;

typedef struct { int8_t a[N+2]; int C[N]; int R[2*N+2]; int P[N+1]; int E; } State;
static State eli, save1;

static inline int A(int i){ return (i>=1 && i<=N) ? a[i] : 0; }

static void initState(void){
    memset(C,0,sizeof(C)); memset(R,0,sizeof(R));
    for (int k=1;k<N;k++){ int s=0; for(int i=1;i+k<=N;i++) s+=a[i]*a[i+k]; C[k]=s; }
    for (int K=2;K<=2*N;K++){ int s=0; for(int m=1;m<=N;m++){ int j=K-m; if(j>=1&&j<=N) s+=a[m]*a[j]; } R[K]=s; }
    for (int j=1;j<=N;j++){ int s=0; for(int k=1;k<N;k++) s+=C[k]*(A(j+k)+A(j-k)); P[j]=s; }
    int e=0; for (int k=1;k<N;k++) e+=C[k]*C[k];
    curE=e;
    if (e<bestE){ bestE=e; memcpy(bestSeq,a,N+1);
        FILE *f=fopen("/work/best_seq.txt","w"); if(f){ for(int i=1;i<=N;i++) fputc(bestSeq[i]>0?'+':'-',f); fputc('\n',f); fclose(f);} }
}

static inline int dE(int j){ return -4*a[j]*P[j] + 4*(N + R[2*j] - 2); }

static inline void applyFlip(int j){
    int aj = a[j];
    for (int jj=1; jj<=N; jj++){
        if (jj==j){ newP[jj] = P[jj] - 2*aj*N - 2*aj*R[2*j] + 4*aj; continue; }
        int k = jj>j ? jj-j : j-jj;
        int dk = -2*aj*(A(j+k)+A(j-k));
        newP[jj] = P[jj] - 4*aj*C[k] - 2*aj*R[j+jj] + 4*a[jj] - 2*aj*dk;
    }
    for (int k=1;k<N;k++) C[k] += -2*aj*(A(j+k)+A(j-k));
    for (int m=1;m<=N;m++){ int K=j+m; if (K!=2*j) R[K] += -4*aj*a[m]; }
    a[j] = (int8_t)(-aj);
    memcpy(P,newP,sizeof(int)*(N+1));
}

static inline void saveState(State *s){
    memcpy(s->a,a,sizeof(s->a)); memcpy(s->C,C,sizeof(s->C));
    memcpy(s->R,R,sizeof(s->R)); memcpy(s->P,P,sizeof(s->P)); s->E=curE;
}
static inline void loadState(const State *s){
    memcpy(a,s->a,sizeof(s->a)); memcpy(C,s->C,sizeof(s->C));
    memcpy(R,s->R,sizeof(s->R)); memcpy(P,s->P,sizeof(s->P)); curE=s->E;
}

static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static void newBest(void){
    bestE = curE; memcpy(bestSeq,a,N+1);
    FILE *f=fopen("/work/best_seq.txt","w"); if(f){ for(int i=1;i<=N;i++) fputc(bestSeq[i]>0?'+':'-',f); fputc('\n',f); fclose(f);}
}

// descend to local optimum (best improvement), returns energy
static long long gflips=0;
static int descend(void){
    while(1){
        int bj=-1, bd=0;
        for (int j=1;j<=N;j++){
            int d = dE(j);
            if (d<bd){ bd=d; bj=j; }
        }
        if (bj<0) return curE;
        applyFlip(bj); curE += bd; gflips++;
    }
}

static double now(clock_t t0){ return (double)(clock()-t0)/CLOCKS_PER_SEC; }

int main(int argc, char **argv){
    double tl   = argc>1 ? atof(argv[1]) : 10.0;
    rs          = argc>2 ? strtoull(argv[2],0,10) : 12345;
    rs = rs*6364136223846793005ULL + 1442695040888963407ULL; if(!rs) rs=7;
    int mode    = argc>3 ? atoi(argv[3]) : 0;      // 0=ILS, 1=tabu, 2=ILS+tabu hybrid
    int p1      = argc>4 ? atoi(argv[4]) : 12;     // ILS: kickmax ; tabu: tmin
    int p2      = argc>5 ? atoi(argv[5]) : 0;      // ILS: thresh ; tabu: tmax
    long long p3= argc>6 ? atoll(argv[6]) : 0;     // tabu: runIters
    clock_t t0=clock();
    long long iters=0, descs=0, restarts=0;

    if (argc>7){
        FILE *f=fopen(argv[7],"r");
        if(f){ int n=0,c; while((c=fgetc(f))!=EOF && n<N){ if(c=='+'||c=='-'){ a[++n]= c=='+'?1:-1; } } fclose(f);
               if(n==N){ for(int i=1;i<=N;i++){} initState(); } }
    }
    int haveStart = (bestE!=INT_MAX);

    while (now(t0) < tl){
        if (!haveStart){
            for (int i=1;i<=N;i++) a[i] = (rnd()&1)?1:-1;
        } else if (restarts==0 && bestE!=INT_MAX){
            memcpy(a,bestSeq,N+1);
        }
        haveStart = 1;
        initState();
        if (mode==0 || mode==2){
            int E = descend(); descs++;
            if (E<bestE) newBest();
            saveState(&eli);
            long long inner=0;
            while (now(t0) < tl){
                // kick
                saveState(&save1);
                int k = 1 + (int)(rnd()%(unsigned)p1);
                for (int t=0;t<k;t++){ int j=1+(int)(rnd()%N); int d=dE(j); applyFlip(j); curE += d; }
                // careful: applyFlip changes curE implicitly? no -> recompute
                { int e=0; for (int kk=1;kk<N;kk++) e+=C[kk]*C[kk]; curE=e; }
                int E2 = descend(); descs++;
                if (E2 < bestE) newBest();
                if (E2 <= eli.E + p2){ saveState(&eli); }  // accept (elite update)
                else { loadState(&save1); }
                if (++inner % 4096 == 0 && now(t0)>=tl) break;
                if (inner % 200000 == 0){ // random restart from elite occasionally
                    loadState(&eli);
                }
            }
        } else {
            int tmin=p1, tmax=p2>p1?p2:p1+1;
            long long runIters = p3>0?p3:200000;
            for (int j=0;j<=N;j++) tabu[j]=0;
            long long iter=0;
            while (iter<runIters && now(t0)<tl){
                int bj=-1,bd=INT_MAX;
                for (int j=1;j<=N;j++){
                    int d=dE(j);
                    if (tabu[j]>(int)iter && curE+d>=bestE) continue;
                    if (d<bd){ bd=d; bj=j; }
                }
                if (bj<0){ bj=1+(int)(rnd()%N); bd=dE(bj); }
                applyFlip(bj); curE+=bd; iter++; iters++;
                tabu[bj]=(int)(iter+tmin+(int)(rnd()%(unsigned)(tmax-tmin+1)));
                if (curE<bestE) newBest();
            }
            memcpy(a,bestSeq,N+1); restarts++;
        }
        if (mode==1) { /* tabu handles restarts inside */ }
    }
    printf("mode=%d p1=%d p2=%d bestE=%d descs=%lld flips=%lld tabu_iters=%lld\n",mode,p1,p2,bestE,descs,gflips,iters);
    return 0;
}
