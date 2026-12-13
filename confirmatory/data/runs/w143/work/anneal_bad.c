#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define MAXN 20
int n;
int L[MAXN][MAXN];
int tv[MAXN][MAXN];
long long total;
int tau[MAXN], seen[MAXN];

static inline unsigned long long rnd_state;
static inline unsigned long long xr(void){ rnd_state^=rnd_state<<13; rnd_state^=rnd_state>>7; rnd_state^=rnd_state<<17; return rnd_state; }
static inline int rnd(int m){ return (int)(xr()%(unsigned long long)m); }

int comp_t(int r1,int r2){
    for(int c=0;c<n;c++) tau[L[r1][c]]=L[r2][c];
    for(int i=0;i<n;i++) seen[i]=0;
    int t=0;
    for(int x=0;x<n;x++){
        if(!seen[x] && tau[x]!=x){
            int y=x,len=0;
            while(!seen[y]){ seen[y]=1; y=tau[y]; len++; }
            if(len==2) t++;
        }
    }
    return t;
}

void init_tv(void){
    total=0;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++) tv[i][j]=0;
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){ tv[i][j]=tv[j][i]=comp_t(i,j); total+=tv[i][j]; }
}

void read_file(const char*fn){
    FILE*f=fopen(fn,"r"); if(!f){fprintf(stderr,"cannot open %s\n",fn);exit(1);} 
    n=0; char line[4096];
    while(fgets(line,sizeof line,f)){
        int cnt=0, v; char*p=line;
        while(sscanf(p,"%d%n",&v,&cnt)==1){ if(cnt<=0)break; L[n][ (int)0 ]=L[n][0]; p+=cnt; 
            /* handled below */ break; }
        if(n<MAXN){ int k=0; p=line; int off;
            while(k<n || k<MAXN){ int val; int c2; if(sscanf(p,"%d%n",&val,&c2)!=1) break; L[n][k++]=val; p+=c2; }
            if(k>0){ if(n==0) n=k; }
            n++;
        }
    }
    fclose(f);
}
