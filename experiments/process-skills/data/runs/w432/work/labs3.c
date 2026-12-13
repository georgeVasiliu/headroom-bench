#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define N 178
#define OFF 200
static int A[OFF+N+OFF+8];
static int C[N+2];
static long long E, bestE;
static int best_a[N+2];
static uint64_t rs;
static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static void compute_all(void){
    for(int k=1;k<N;k++){int c=0;for(int i=1;i+k<=N;i++)c+=A[OFF+i]*A[OFF+i+k];C[k]=c;}
    long long e=0;for(int k=1;k<N;k++)e+=(long long)C[k]*C[k];E=e;
}
static long long fullE(void){long long e=0;for(int k=1;k<N;k++){int c=0;for(int i=1;i+k<=N;i++)c+=A[OFF+i]*A[OFF+i+k];e+=(long long)c*c;}return e;}

static inline long long delta(int i){
    int si=A[OFF+i];
    const int*pl=&A[OFF+i-1];
    const int*pr=&A[OFF+i+1];
    long long de=0;
    for(int k=1;k<N;k++){
        int b=(*pl--)+(*pr++);
        de+=4*b*(b-si*C[k]);
    }
    return de;
}
static inline void apply(int i){
    int si=A[OFF+i];
    const int*pl=&A[OFF+i-1];
    const int*pr=&A[OFF+i+1];
    for(int k=1;k<N;k++){
        int b=(*pl--)+(*pr++);
        C[k]+=-2*si*b;
    }
    A[OFF+i]=-si;
}

static void save(const char*p){
    FILE*f=fopen(p,"w");
    for(int i=1;i<=N;i++)fputc(best_a[i]>0?'+':'-',f);
    fputc('\n',f);fclose(f);
}

int main(int argc,char**argv){
    rs=strtoull(argv[1],0,10)*0x9E3779B97F4A7C15ull+12345;
    long long iters=atoll(argv[2]);
    const char*out=argv[3];
    long long tb=argc>4?atol(argv[4]):8;
    long long ts=argc>5?atol(argv[5]):10;
    long long stall=argc>6?atoll(argv[6]):300000;
    bestE=1LL<<60;
    int seedinit=0;
    if(argc>7){
        FILE*f=fopen(argv[7],"r"); if(!f){fprintf(stderr,"no init file\n");return 1;}
        int cnt=0,ch; memset(A,0,sizeof(A));
        while((ch=fgetc(f))!=EOF){ if(ch=='+'){A[OFF+cnt+1]=1;cnt++;} else if(ch=='-'){A[OFF+cnt+1]=-1;cnt++;} }
        fclose(f);
        if(cnt!=N){fprintf(stderr,"bad init len %d\n",cnt);return 1;}
        compute_all(); bestE=E; memcpy(best_a,A+OFF,sizeof(int)*(N+2)); save(out); seedinit=1;
        fprintf(stderr,"seeded E=%lld\n",E);
    }
    static long long del[N+2],tabu[N+2];
    long long it=0,last=0,restarts=0; long long dbgLast=1LL<<60;
    while(it<iters){
        if(!(restarts==0 && seedinit)){
        memset(A,0,sizeof(A));
        if(restarts%2==1 && bestE<(1LL<<50)){
            for(int i=1;i<=N;i++)A[OFF+i]=best_a[i];
            int nf=2+(int)(xr()%8);
            for(int t=0;t<nf;t++){int p=(int)(xr()%N+1);A[OFF+p]=-A[OFF+p];}
        } else {
            for(int i=1;i<=N;i++)A[OFF+i]=(xr()&1)?1:-1;
        }
        }
        compute_all();
        for(int i=0;i<=N+1;i++)tabu[i]=-1; if(it>last)last=it; last=it;
        while(it<iters){
            it++;
            long long bd=1LL<<62;int bi=-1;
            for(int i=1;i<=N;i++){
                long long d=delta(i);
                del[i]=d;
                if(tabu[i]<it){ if(d<bd){bd=d;bi=i;} }
                else if(E+d<bestE){ if(d<bd){bd=d;bi=i;} }
            }
            if(bi<0){bi=(int)(xr()%N+1);bd=del[bi];}
            apply(bi); E+=bd;
            tabu[bi]=it+tb+(long long)(xr()%ts);
            if(E<bestE){bestE=E;memcpy(best_a,A+OFF,sizeof(int)*(N+2));last=it;save(out);
              if(bestE<dbgLast){dbgLast=bestE;fprintf(stderr,"it=%lld bestE=%lld\n",it,bestE);} }
            if(it-last>stall)break;
        }
        restarts++;
    }
    fprintf(stderr,"bestE=%lld restarts=%lld it=%lld\n",bestE,restarts,it);
    return 0;
}
