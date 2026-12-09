#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define MAXN 700
static int N;
static int x[MAXN+1];
static int W[MAXN+1][MAXN+1];
static long long g[MAXN+1];
static long long E;
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int n){ return (int)(xr()%(unsigned long long)n); }

static void buildW(void){
    memset(W,0,sizeof(W));
    for(int d=1;d<=N;d++){ int c=N/d+1;
        for(int a=d;a<=N;a+=d) for(int b=d;b<=N;b+=d){
            int m = a>b?a:b;
            W[a][b] += c - m/d;
        }
    }
}
static void computeE(void){
    E=0;
    for(int i=1;i<=N;i++){ long long s=0; for(int j=1;j<=N;j++) s+= (long long)W[i][j]*x[j]; g[i]=s; E += x[i]*s; }
}
static inline long long d1(int p){ return -4LL*x[p]*g[p] + 4LL*W[p][p]; }
static inline void flip(int p){ long long v=x[p]; E += d1(p); x[p]=-v;
    for(int j=1;j<=N;j++) g[j] -= 2*v*(long long)W[p][j]; }

static int saveBest(const char*fn){
    FILE*f=fopen(fn,"w"); if(!f) return 1; for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f); return 0;
}

int main(int argc,char**argv){
    N=650;
    const char* initf=argv[1]; const char* outf=argv[2]; double TL=atof(argv[3]);
    int max3=atoi(argv[4]);
    double t0=now();
    buildW();
    FILE*f=fopen(initf,"r"); int c,i=1; while((c=fgetc(f))!=EOF&&i<=N){ if(c=='+'){x[i]=1;i++;} else if(c=='-'){x[i]=-1;i++;} } fclose(f);
    computeE();
    fprintf(stderr,"start E=%lld (t=%.1f)\n",E,now()-t0);
    /* 1-flip descent */
    int imp=1;
    while(imp){ imp=0;
        for(int p=1;p<=N;p++){ if(d1(p)<0){ flip(p); imp=1; } }
        if(now()-t0>TL) break;
    }
    fprintf(stderr,"after 1flip E=%lld\n",E);
    /* 2-flip best improvement */
    while(now()-t0<TL){
        long long bestd=0; int bp=0,bq=0;
        for(int p=1;p<=N;p++){ long long dp=d1(p); int xp=x[p];
            for(int q=p+1;q<=N;q++){
                long long d = dp + d1(q) + 8LL*W[p][q]*xp*x[q];
                if(d<bestd){ bestd=d; bp=p; bq=q; }
            }
        }
        if(bestd<0){ flip(bp); flip(bq); }
        else break;
    }
    fprintf(stderr,"after 2flip E=%lld (t=%.1f)\n",E,now()-t0);
    /* 3-flip first improvement */
    for(int round=0; round<max3; round++){
        long long bestd=0; int bp=0,bq=0,br=0;
        int found=0;
        for(int p=1;p<=N&&!found;p++){ long long dp=d1(p); int xp=x[p];
            for(int q=p+1;q<=N&&!found;q++){ long long dq=d1(q); int xq=x[q];
                long long dpq = dp+dq+8LL*W[p][q]*xp*xq;
                for(int r=q+1;r<=N;r++){
                    long long d = dpq + d1(r) + 8LL*(W[p][r]*xp*x[r] + W[q][r]*xq*x[r]);
                    if(d<0){ bestd=d;bp=p;bq=q;br=r;found=1;break; }
                }
            }
        }
        if(found){ flip(bp);flip(bq);flip(br);
            /* re-descend with 1 and 2 flips */
            int im=1; while(im){ im=0; for(int p=1;p<=N;p++) if(d1(p)<0){flip(p);im=1;}
                for(int p=1;p<=N&&!im;p++) for(int q=p+1;q<=N;q++){ if(d1(p)+d1(q)+8LL*W[p][q]*x[p]*x[q]<0){flip(p);flip(q);im=1;break;} }
            }
            fprintf(stderr,"  3flip-> E=%lld t=%.1f\n",E,now()-t0); fflush(stderr);
            saveBest(outf);
        } else break;
        if(now()-t0>TL) break;
    }
    fprintf(stderr,"final E=%lld\n",E);
    saveBest(outf);
    return 0;
}
