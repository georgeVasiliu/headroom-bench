#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXN 256
static int n, c;          /* n odd, center index c=(n-1)/2 */
static signed char a[MAXN];
static int C[MAXN];
static int best_E = 1<<30;
static signed char best_a[MAXN];
static unsigned long long rs = 88172645463325252ULL;
static const char *OUT;

static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr()%(unsigned)m); }

static void build_from_half(const signed char *h){ /* h[0..c] */
    for(int i=0;i<=c;i++) a[c-i]=h[i];
    for(int i=1;i<=c;i++) a[c+i]=(signed char)((i&1)?-h[i]:h[i]);
}
static void to_half(signed char *h){ for(int i=0;i<=c;i++) h[i]=a[c-i]; }

static void computeC(void){
    for(int k=1;k<n;k++){ int s=0; for(int i=0;i+k<n;i++) s+=a[i]*a[i+k]; C[k]=s; }
}
static int energy(void){ int E=0; for(int k=2;k<n;k+=2) E+=C[k]*C[k]; return E; }

static inline void flip_single(int j){
    int aj=a[j];
    for(int k=1;k<n;k++){
        int s=0;
        if(j+k<n) s+=a[j+k];
        if(j-k>=0) s+=a[j-k];
        C[k]-=2*aj*s;
    }
    a[j]=(signed char)(-aj);
}
static void apply_move(int p){
    int u=p, v=(p==c)?-1:2*c-p;
    flip_single(u);
    if(v>=0) flip_single(v);
}
static int delta_move(int p){
    int u=p, v=(p==c)?-1:2*c-p;
    int au=a[u], av=(v>=0)?a[v]:0;
    int d=0;
    for(int k=2;k<n;k+=2){
        int s=au*((u+k<n?a[u+k]:0)+(u-k>=0?a[u-k]:0));
        if(v>=0) s+=av*((v+k<n?a[v+k]:0)+(v-k>=0?a[v-k]:0));
        int c2=C[k]-2*s;
        if(v>=0 && k==v-u) c2+=4*au*av;
        d+=c2*c2-C[k]*C[k];
    }
    return d;
}
static void savebest(void){
    FILE*f=fopen(OUT,"w");
    for(int i=0;i<n;i++) fputc(best_a[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}

#ifndef TEST
int main(int argc,char**argv){
    long long iters=atoll(argv[1]);
    int tlo=atoi(argv[2]), thi=atoi(argv[3]);
    rs^=(unsigned long long)atoll(argv[4])*2654435761ULL+999ULL;
    OUT=argv[5];
    long long stall_lim=atoll(argv[6]);
    n=atoi(argv[7]); c=(n-1)/2;
    int nf=c+1;
    int d[MAXN], tabu[MAXN];
    long long total=0; int restarts=0;
    double t0=(double)clock()/CLOCKS_PER_SEC;
    signed char h[MAXN];
    while(total<iters){
        if(restarts==0){ for(int i=0;i<nf;i++) h[i]=(xr()&1)?1:-1; }
        else { to_half(h); int p=1+rnd(6); for(int q=0;q<p;q++){ int z=rnd(nf); h[z]=(signed char)-h[z]; } }
        build_from_half(h); computeC();
        int E=energy();
        restarts++;
        memset(tabu,0,sizeof(tabu));
        long long it=0, stall=0;
        while(total<iters){
            it++; total++;
            int bi=-1,bd=1<<30,cnt=0;
            for(int p=0;p<nf;p++){
                int dd=delta_move(p);
                if(tabu[p]>it && !(E+dd<best_E)) continue;
                if(dd<bd){ bd=dd; bi=p; cnt=1; }
                else if(dd==bd){ cnt++; if(rnd(cnt)==0) bi=p; }
            }
            if(bi<0){ memset(tabu,0,sizeof(tabu)); continue; }
            apply_move(bi);
            E+=bd;
            tabu[bi]=(int)(it+tlo+rnd(thi-tlo+1));
            if(E<best_E){ best_E=E; memcpy(best_a,a,n); savebest(); stall=0; }
            else if(++stall>stall_lim) break;
        }
    }
    double t1=(double)clock()/CLOCKS_PER_SEC;
    fprintf(stderr,"skew n=%d best_E=%d iters=%lld restarts=%d time=%.2f rate=%.0f/s\n",n,best_E,total,restarts,t1-t0,total/(t1-t0));
    savebest();
    return 0;
}
#endif
