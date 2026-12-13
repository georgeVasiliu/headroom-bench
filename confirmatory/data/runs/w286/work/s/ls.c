#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 20
static int L[N][N], pos[N][N], colpos[N][N];
static int total;

static inline unsigned rnd(unsigned *s){ *s^=*s<<13; *s^=*s>>17; *s^=*s<<5; return *s; }

static int cnt2(int s,int u){
    int nx[N],vis[N],cnt=0,r;
    for(r=0;r<N;r++) nx[r]=colpos[s][pos[u][r]];
    memset(vis,0,sizeof vis);
    for(r=0;r<N;r++) if(!vis[r]){
        int len=0,x=r;
        while(!vis[x]){vis[x]=1;len++;x=nx[x];}
        if(len==2) cnt++;
    }
    return cnt;
}
static int fullscore(void){
    int s,u,t=0;
    for(s=0;s<N;s++)for(u=s+1;u<N;u++)t+=cnt2(s,u);
    return t;
}
static void rebuild(void){
    int r,c,s;
    for(s=0;s<N;s++)for(r=0;r<N;r++){pos[s][r]=-1;}
    for(r=0;r<N;r++)for(c=0;c<N;c++){int v=L[r][c];pos[v][r]=c;colpos[v][c]=r;}
}
/* apply swap of symbols s,u on given rows */
static void apply_swap(int s,int u,int *rows,int k){
    int i;
    for(i=0;i<k;i++){int r=rows[i];int cs=pos[s][r],cu=pos[u][r];
        L[r][cs]=u;L[r][cu]=s;pos[s][r]=cu;pos[u][r]=cs;}
    for(i=0;i<k;i++){int r=rows[i];colpos[s][pos[s][r]]=r;colpos[u][pos[u][r]]=r;}
}
int main(int argc,char**argv){
    int seed=atoi(argv[1]); long iters=atol(argv[2]); double T0=atof(argv[3]),T1=atof(argv[4]);
    const char*inp=argv[5]; const char*outp=argv[6];
    FILE*f=fopen(inp,"r");int r,c;
    for(r=0;r<N;r++)for(c=0;c<N;c++) if(fscanf(f,"%d",&L[r][c])!=1) return 1;
    fclose(f);
    rebuild(); total=fullscore();
    fprintf(stderr,"start %d\n",total);
    int best=total; int BL[N][N]; memcpy(BL,L,sizeof L);
    unsigned st=seed*2654435761u+12345;
    long it; int aff[2*N],na;
    for(it=0;it<iters;it++){
        double frac=(double)it/(double)iters;
        double T=T0*pow(T1/T0,frac);
        int s=rnd(&st)%N,u=rnd(&st)%N;
        if(s==u){u=(u+1)%N;}
        /* build cycles of tau */
        int nx[N],vis[N],cycstart[N],ncyc=0;
        for(r=0;r<N;r++) nx[r]=colpos[s][pos[u][r]];
        memset(vis,0,sizeof vis);
        for(r=0;r<N;r++) if(!vis[r]){cycstart[ncyc++]=r;int x=r;while(!vis[x]){vis[x]=1;x=nx[x];}}
        int pick=rnd(&st)%ncyc; int rows[N],k=0,x=cycstart[pick];
        do{rows[k++]=x;x=nx[x];}while(x!=cycstart[pick]);
        /* affected pairs */
        na=0;
        {int v;for(v=0;v<N;v++){if(v!=u)aff[na++]=s*N+v; if(v!=s)aff[na++]=u*N+v;}}
        /* note: pair (s,v) and (u,v); ensure s<u normalized inside cnt2 via order */
        int oldc[2*N];
        for(int i=0;i<na;i++){int a=aff[i]/N,b=aff[i]%N;if(a>b){int t=a;a=b;b=t;}oldc[i]=cnt2(a,b);}
        apply_swap(s,u,rows,k);
        int newtot=total;
        for(int i=0;i<na;i++){int a=aff[i]/N,b=aff[i]%N;if(a>b){int t=a;a=b;b=t;}newtot+=cnt2(a,b)-oldc[i];}
        int d=newtot-total;
        int acc = (d>=0);
        if(!acc){ double p=exp((double)d/T); if((double)(rnd(&st)%1000000)/1000000.0 < p) acc=1; }
        if(acc){ total=newtot;
            if(total>best){best=total;memcpy(BL,L,sizeof L);
              FILE*g=fopen(outp,"w");for(r=0;r<N;r++){for(c=0;c<N;c++)fprintf(g,c?" %d":"%d",L[r][c]);fprintf(g,"\n");}fclose(g);
            }
        } else { apply_swap(s,u,rows,k); }
    }
    fprintf(stderr,"best %d final_total %d fullscore %d\n",best,total,fullscore());
    printf("%d\n",best);
    return 0;
}
