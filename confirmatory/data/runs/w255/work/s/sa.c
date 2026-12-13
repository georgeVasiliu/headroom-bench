#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define MAXN 32
static int n;
static int L[MAXN][MAXN];
static int pos[MAXN][MAXN]; /* pos[r][s] = column of symbol s in row r */
static int cnt[MAXN][MAXN]; /* cnt[a][b] a<b intercalates between rows a,b */
static int total;

static inline int paircount(const int *a, const int *pb){
    int c=0;
    for(int x=0;x<n;x++){int d=pb[a[x]]; if(d>x && pb[a[d]]==x) c++;}
    return c;
}
static void compute_all(void){
    total=0;
    for(int a=0;a<n;a++)for(int b=a+1;b<n;b++){int v=paircount(L[a],pos[b]);cnt[a][b]=cnt[b][a]=v;total+=v;}
}
static void upd_pos(int r){for(int c=0;c<n;c++)pos[r][L[r][c]]=c;}
static void load(FILE*f){
    for(int r=0;r<n;r++)for(int c=0;c<n;c++){ if(fscanf(f,"%d",&L[r][c])!=1){fprintf(stderr,"bad input\n");exit(1);} }
    for(int r=0;r<n;r++)upd_pos(r);
    compute_all();
}
static void save(const char*path){
    FILE*f=fopen(path,"w");
    for(int r=0;r<n;r++){for(int c=0;c<n;c++){fprintf(f,c?" %d":"%d",L[r][c]);}fprintf(f,"\n");}
    fclose(f);
}
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int m){return (int)(rnd()%(unsigned long long)m);}
static inline double rndf(void){return (rnd()>>11)*(1.0/9007199254740992.0);}

int main(int argc,char**argv){
    n=atoi(argv[1]);
    const char*start=argv[2]; const char*out=argv[3];
    double T0=atof(argv[4]); double T1=atof(argv[5]);
    double timelimit=atof(argv[6]); int seed=atoi(argv[7]);
    rs^= (unsigned long long)seed*2654435761ULL+12345;
    FILE*f=fopen(start,"r"); if(!f){fprintf(stderr,"no start\n");return 1;} load(f); fclose(f);
    int best=total; static int BL[MAXN][MAXN]; memcpy(BL,L,sizeof(L));
    fprintf(stderr,"start total=%d\n",total);
    int newL[MAXN], newL2[MAXN]; int cyc[MAXN]; int incyc[MAXN];
    clock_t t0=clock();
    double T=T0; long long iter=0;
    double Tcur=T0;
    while(1){
        if((iter&1023)==0){
            double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
            if(el>timelimit) break;
            Tcur=T0*pow(T1/T0, el/timelimit);
        }
        iter++;
        int r1=rndi(n), r2=rndi(n);
        if(r1==r2) continue;
        /* find cycle from random column */
        int startc=rndi(n);
        int k=0; int c=startc;
        /* walk: pi(c)=pos[r2][L[r1][c]] */
        while(1){ cyc[k++]=c; int d=pos[r2][L[r1][c]]; if(d==startc) break; c=d; if(k>n) break; }
        if(k<2) continue;
        memcpy(newL,L[r1],sizeof(int)*n); memcpy(newL2,L[r2],sizeof(int)*n);
        for(int i=0;i<k;i++){ int cc=cyc[i]; newL[cc]=L[r2][cc]; newL2[cc]=L[r1][cc]; }
        int delta=0;
        for(int r3=0;r3<n;r3++){ if(r3==r1||r3==r2) continue;
            delta += paircount(newL,pos[r3])-cnt[r1][r3];
            delta += paircount(newL2,pos[r3])-cnt[r2][r3];
        }
        int acc=0;
        if(delta>=0) acc=1; else if(rndf()<exp(delta/Tcur)) acc=1;
        if(acc){
            memcpy(L[r1],newL,sizeof(int)*n); memcpy(L[r2],newL2,sizeof(int)*n);
            upd_pos(r1); upd_pos(r2);
            for(int r3=0;r3<n;r3++){ if(r3==r1||r3==r2) continue;
                cnt[r1][r3]=cnt[r3][r1]=paircount(L[r1],pos[r3]);
                cnt[r2][r3]=cnt[r3][r2]=paircount(L[r2],pos[r3]);
            }
            total+=delta;
            if(total>best){ best=total; memcpy(BL,L,sizeof(L)); save(out); fprintf(stderr,"iter %lld new best %d\n",iter,best);}
        }
    }
    memcpy(L,BL,sizeof(L)); for(int r=0;r<n;r++)upd_pos(r); compute_all();
    save(out);
    printf("best %d total %d iters %lld\n",best,total,iter);
    return 0;
}
