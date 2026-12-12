#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 504
static int nbr[N][6];
static int idx3(int x,int y,int z){return (x*8+y)*9+z;}
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rnd01(void){return (rnd()>>11)*(1.0/9007199254740992.0);}
static int inp[N];
static int testpat(int *pat,int p){
    memset(inp,0,sizeof(int)*N);
    int cur=0; inp[0]=1; int len=1; int i=0;
    while(len<N){
        int d=pat[i%p]; i++;
        int nx=nbr[cur][d];
        if(inp[nx]) break;
        int c=0;
        for(int k=0;k<6;k++) if(inp[nbr[nx][k]]) c++;
        if(c!=1) break;
        inp[nx]=1; cur=nx; len++;
    }
    return len;
}
#define MAXP 32
int bestpat[MAXP]; int bestp; int bestlen=0;
int main(int argc,char**argv){
    for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){
        int i=idx3(x,y,z),t=0;
        nbr[i][t++]=idx3((x+1)%7,y,z); nbr[i][t++]=idx3((x+6)%7,y,z);
        nbr[i][t++]=idx3(x,(y+1)%8,z); nbr[i][t++]=idx3(x,(y+7)%8,z);
        nbr[i][t++]=idx3(x,y,(z+1)%9); nbr[i][t++]=idx3(x,y,(z+8)%9);
    }
    double tl = argc>1?atof(argv[1]):10.0;
    clock_t t0=clock();
    int pat[MAXP],cur[MAXP],tmp[MAXP];
    while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
        int p = 3 + (int)(rnd()%10);
        for(int i=0;i<p;i++) pat[i]=(int)(rnd()%6);
        int cl=testpat(pat,p);
        /* hill climb */
        for(int it=0;it<200;it++){
            memcpy(tmp,pat,sizeof(int)*p);
            int j=(int)(rnd()%p); tmp[j]=(int)(rnd()%6);
            int nl=testpat(tmp,p);
            if(nl>=cl){ cl=nl; memcpy(pat,tmp,sizeof(int)*p); }
            if(cl>bestlen){ bestlen=cl; bestp=p; memcpy(bestpat,pat,sizeof(int)*p);
                fprintf(stderr,"len %d p %d :",cl,p); for(int i=0;i<p;i++)fprintf(stderr," %d",pat[i]); fprintf(stderr,"\n");
            }
        }
    }
    printf("BEST %d p=%d :",bestlen,bestp); for(int i=0;i<bestp;i++)printf(" %d",bestpat[i]); printf("\n");
    return 0;
}
