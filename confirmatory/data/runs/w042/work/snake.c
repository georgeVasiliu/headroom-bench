#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)

static int nb[NV][6];
static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline unsigned rndn(unsigned n){ return (unsigned)(rnd()%(unsigned long long)n); }

static unsigned char vis[NV];

/* deque buffer: path vertices in buf[head..tail] */
#define BUFSZ (2*NV)
static int buf[BUFSZ];
static int bestPath[NV];
static int bestLen=0;

static int policy=0; /* bit0: choose among candidates by freedom */

/* count free neighbors of w (unvisited neighbors), excluding vertex cur (which is visited anyway) */
static inline int freedom(int w){
    int f=0;
    for(int k=0;k<6;k++) if(!vis[nb[w][k]]) f++;
    return f;
}

/* collect candidates for extending beyond endpoint cur */
static int candidates(int cur,int *cand){
    int n=0;
    for(int k=0;k<6;k++){
        int w=nb[cur][k];
        if(vis[w]) continue;
        int ok=1;
        for(int j=0;j<6;j++){ int u=nb[w][j]; if(u!=cur && vis[u]){ok=0;break;} }
        if(ok) cand[n++]=w;
    }
    return n;
}

/* grow from both ends; returns length. buf/head/tail given by pointer */
static int grow(int *b,int *hp,int *tp){
    int head=*hp, tail=*tp;
    int cand[6];
    for(;;){
        int nf=candidates(b[head],cand);
        int nc=nf;
        int nfront=nf;
        int candB[6];
        int nbk=candidates(b[tail],candB);
        int choice; /* 0 = front, 1 = back */
        if(nfront==0 && nbk==0) break;
        if(nfront==0) choice=1;
        else if(nbk==0) choice=0;
        else choice = (rndn(2)==0)?0:1;
        int n = (choice==0)? nfront : nbk;
        int *cc = (choice==0)? cand : candB;
        int pick;
        if(policy==0){
            pick = cc[rndn(n)];
        } else {
            /* pick candidate with max freedom, tie random */
            int bf=-1,bi=0,cnt=0;
            for(int i=0;i<n;i++){ int f=freedom(cc[i]); if(f>bf){bf=f;bi=i;cnt=1;} else if(f==bf){cnt++; if(rndn(cnt)==0) bi=i;} }
            pick=cc[bi];
        }
        vis[pick]=1;
        if(choice==0){ b[--head]=pick; } else { b[++tail]=pick; }
    }
    *hp=head; *tp=tail;
    return tail-head+1;
}

static void clearvis(int *b,int head,int tail){
    for(int i=head;i<=tail;i++) vis[b[i]]=0;
}

static void saveBest(int *b,int head,int len){
    for(int i=0;i<len;i++) bestPath[i]=b[head+i];
    bestLen=len;
    FILE*f=fopen("best_tmp.txt","w");
    for(int i=0;i<len;i++){ int v=bestPath[i]; int z=v%NZ; int y=(v/NZ)%NY; int x=v/(NY*NZ); fprintf(f,"%d %d %d\n",x,y,z);}
    fclose(f);
}

int main(int argc,char**argv){
    /* build graph */
    for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
        int v=vid(x,y,z);
        nb[v][0]=vid((x+1)%NX,y,z);
        nb[v][1]=vid((x+NX-1)%NX,y,z);
        nb[v][2]=vid(x,(y+1)%NY,z);
        nb[v][3]=vid(x,(y+NY-1)%NY,z);
        nb[v][4]=vid(x,y,(z+1)%NZ);
        nb[v][5]=vid(x,y,(z+NZ-1)%NZ);
    }
    if(argc>1) rs = strtoull(argv[1],0,10)*2654435761ULL+12345;
    if(argc>2) policy = atoi(argv[2]);
    int iters = (argc>3)? atoi(argv[3]) : 2000;
    long long sum=0; int mx=0;
    for(int it=0;it<iters;it++){
        memset(vis,0,NV);
        int s=rndn(NV);
        int head=NV, tail=NV;
        buf[head]=s; vis[s]=1;
        int len=grow(buf,&head,&tail);
        sum+=len; if(len>mx) mx=len;
        if(len>bestLen) saveBest(buf,head,len);
        clearvis(buf,head,tail);
    }
    printf("policy=%d iters=%d mean=%.2f max=%d best=%d\n",policy,iters,(double)sum/iters,mx,bestLen);
    return 0;
}
