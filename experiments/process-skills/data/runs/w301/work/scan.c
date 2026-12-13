#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <stdint.h>

#define N 178
static long long bestE;
static int bestseq[N];
static char bestname[256];
static double t0;
static double cpu_now(void){return (double)clock()/CLOCKS_PER_SEC;}

static void save_best(void){
    FILE*f=fopen("seed_best.txt","w"); if(!f)return;
    for(int i=0;i<N;i++) fputc(bestseq[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
    printf("NEW BEST %lld from %s\n",bestE,bestname); fflush(stdout);
}

static long long *energy;
static int *b;

static void scan_periodic(const int* seq, int L, const char* name){
    if(L<N) return;
    if(cpu_now()-t0 > 55.0) return; /* safety */
    for(int s=0;s<L;s++) energy[s]=0;
    for(int k=1;k<N;k++){
        int m=N-k;
        for(int j=0;j<L;j++) b[j]=seq[j]*seq[(j+k)%L];
        int c=0;
        for(int i=0;i<m;i++) c+=b[i];
        for(int s=0;s<L;s++){
            energy[s]+=(long long)c*c;
            /* slide to s+1 */
            c -= b[s];
            c += b[(s+m)%L];
        }
    }
    for(int s=0;s<L;s++){
        if(energy[s]<bestE){
            bestE=energy[s];
            for(int i=0;i<N;i++) bestseq[i]=seq[(s+i)%L];
            snprintf(bestname,sizeof(bestname),"%s s=%d",name,s);
            save_best();
        }
    }
}

static int is_prime(int n){ if(n<2)return 0; if(n%2==0)return n==2; for(int d=3;(long long)d*d<=n;d+=2) if(n%d==0)return 0; return 1; }

static int legendre_sym(int a,int p){
    if(a%p==0) return 0;
    long long r=1, b=a%p, e=(p-1)/2;
    while(e){ if(e&1) r=r*b%p; b=b*b%p; e>>=1; }
    return r==1?1:-1;
}

static int seqbuf[8192];

static void scan_legendre(int p){
    if(p<N) return;
    for(int z=0;z<2;z++){
        int zero = z? -1:1;
        seqbuf[0]=zero;
        for(int j=1;j<p;j++) seqbuf[j]=legendre_sym(j,p);
        char name[64]; snprintf(name,sizeof(name),"Legendre p=%d z=%d",p,zero);
        scan_periodic(seqbuf,p,name);
    }
}

static int lfsr_base[8192];
static int gen_mseq(int m, uint32_t poly){
    int L=(1<<m)-1;
    uint32_t state=1;
    for(int i=0;i<L;i++){
        lfsr_base[i] = (state&1)?1:-1;
        uint32_t fb=0;
        uint32_t x=state & poly;
        while(x){ fb^=(x&1); x>>=1; }
        state = (state>>1) | (fb<<(m-1));
    }
    return L;
}
static int gcd(int a,int b){while(b){int t=a%b;a=b;b=t;}return a;}

static void scan_mseq(int m, uint32_t poly){
    int L=gen_mseq(m,poly);
    /* verify period: state should return to 1 after L */
    static int dec[8192];
    for(int d=1;d<L;d++){
        if(gcd(d,L)!=1) continue;
        for(int j=0;j<L;j++) dec[j]=lfsr_base[(long long)j*d%L];
        char name[64]; snprintf(name,sizeof(name),"mseq m=%d d=%d",m,d);
        scan_periodic(dec,L,name);
    }
}

int main(int argc,char**argv){
    t0=cpu_now();
    bestE=1000000000000LL;
    energy=malloc(sizeof(long long)*8192);
    b=malloc(sizeof(int)*8192);
    int maxp = argc>1?atoi(argv[1]):2000;
    for(int p=179;p<=maxp;p++) if(is_prime(p)) scan_legendre(p);
    printf("after legendre best %lld\n",bestE); fflush(stdout);
    scan_mseq(8,0x11D);
    scan_mseq(9,0x211);
    scan_mseq(10,0x409);
    scan_mseq(11,0x805);
    scan_mseq(12,0x1053);
    printf("FINAL BEST %lld %s\n",bestE,bestname);
    return 0;
}
