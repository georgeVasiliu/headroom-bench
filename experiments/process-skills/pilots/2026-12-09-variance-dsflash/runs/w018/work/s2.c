#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#ifndef N
#define N 23
#endif
#define NP (N*N)
#define MAXT 40000

static int TA[MAXT],TB[MAXT],TC[MAXT],NT;
static int adjstart[NP+1],*adjlist;
static int cnt_[MAXT];
static int inS[NP],sz;
static int bestS[NP],bestsz=-1;
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned long long)n); }
static inline double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static int order[NP], mark[NP], mklist[NP];

static void build(void){
    NT=0;
    for(int qx=0;qx<N;qx++)for(int qy=0;qy<N;qy++)
      for(int vx=-7;vx<=7;vx++)for(int vy=-7;vy<=7;vy++){
        if(!vx&&!vy)continue;
        int px=qx+3*vx,py=qy+3*vy;
        if(px<0||px>=N||py<0||py>=N)continue;
        TA[NT]=(qx+vx)*N+(qy+vy);TB[NT]=qx*N+qy;TC[NT]=px*N+py;NT++;
      }
    int *deg=calloc(NP,sizeof(int));
    for(int t=0;t<NT;t++){deg[TA[t]]++;deg[TB[t]]++;deg[TC[t]]++;}
    adjstart[0]=0;
    for(int i=0;i<NP;i++)adjstart[i+1]=adjstart[i]+deg[i];
    adjlist=malloc(sizeof(int)*adjstart[NP]);
    int *f=calloc(NP,sizeof(int));
    for(int t=0;t<NT;t++){adjlist[adjstart[TA[t]]+f[TA[t]]++]=t;adjlist[adjstart[TB[t]]+f[TB[t]]++]=t;adjlist[adjstart[TC[t]]+f[TC[t]]++]=t;}
    free(deg);free(f);
}
static void recount(void){
    sz=0;
    for(int t=0;t<NT;t++)cnt_[t]=inS[TA[t]]+inS[TB[t]]+inS[TC[t]];
    for(int i=0;i<NP;i++)sz+=inS[i];
}
static int nviol(void){ int v=0; for(int t=0;t<NT;t++) if(cnt_[t]==3)v++; return v; }
static inline int deltaViol(int p){
    int dv=0;
    if(inS[p]){for(int k=adjstart[p];k<adjstart[p+1];k++) if(cnt_[adjlist[k]]==3) dv--;}
    else {for(int k=adjstart[p];k<adjstart[p+1];k++) if(cnt_[adjlist[k]]==2) dv++;}
    return dv;
}
static inline void toggle(int p){
    int d=inS[p]?-1:1;
    for(int k=adjstart[p];k<adjstart[p+1];k++){int t=adjlist[k];cnt_[t]+=d;}
    sz+=d;inS[p]^=1;
}
static void fill(void){
    for(int pass=0;pass<3;pass++){
        int ch=0;
        for(int i=0;i<NP;i++)order[i]=i;
        for(int i=NP-1;i>0;i--){int j=rndi(i+1);int t=order[i];order[i]=order[j];order[j]=t;}
        for(int i=0;i<NP;i++){int p=order[i];if(!inS[p]&&deltaViol(p)==0){toggle(p);ch=1;}}
        if(!ch)break;
    }
}
static void save(void){
    FILE*f=fopen("best.txt","w");
    for(int i=0;i<NP;i++)if(inS[i])fprintf(f,"%d %d\n",i/N,i%N);
    fclose(f);
    fprintf(stderr,"** best %d t=%.1f\n",bestsz,(double)clock()/CLOCKS_PER_SEC);
}

int main(int argc,char**argv){
    rs=argc>1?strtoull(argv[1],0,10):12345;
    if(!rs)rs=88172645463325252ULL;
    double tl=argc>2?atof(argv[2]):20.0;
    build();
    fprintf(stderr,"NT=%d\n",NT);
    /* seed */
    memset(inS,0,sizeof(inS));
    FILE*f=fopen("seed.txt","r");
    if(f){int a,b;while(fscanf(f,"%d %d",&a,&b)==2) inS[a*N+b]=1;fclose(f);}
    recount();
    if(nviol()==0&&sz>bestsz){bestsz=sz;memcpy(bestS,inS,sizeof(inS));fprintf(stderr,"seed %d\n",sz);}
    if(bestsz<0){memset(inS,0,sizeof(inS));recount();fill();if(sz>bestsz){bestsz=sz;memcpy(bestS,inS,sizeof(inS));}}
    clock_t st=clock();
    long long it=0;
    while(1){
        if((double)(clock()-st)/CLOCKS_PER_SEC>tl)break;
        memcpy(inS,bestS,sizeof(inS));recount();
        double mv=rndd();
        if(mv<0.42){
            /* window removal */
            int w=5+rndi(8); if(w>N)w=N;
            int wx=rndi(N-w+1), wy=rndi(N-w+1);
            for(int yy=wy;yy<wy+w;yy++)for(int xx=wx;xx<wx+w;xx++){int p=xx*N+yy;if(inS[p])toggle(p);}
        } else if(mv<0.75){
            int k=1+rndi(28);
            for(int i=0;i<k;i++){
                int p=rndi(NP),tr=0;
                while(!inS[p]&&tr<30){p=rndi(NP);tr++;}
                if(inS[p])toggle(p);
            }
        } else {
            int p=rndi(NP);
            if(inS[p]){toggle(p);}
            else {
                int nm=0;
                for(int k2=adjstart[p];k2<adjstart[p+1];k2++){
                    int t=adjlist[k2];
                    if(cnt_[t]==2){
                        int a=TA[t],b=TB[t],c=TC[t];
                        int o1,o2;
                        if(a==p){o1=b;o2=c;} else if(b==p){o1=a;o2=c;} else {o1=a;o2=b;}
                        if(!mark[o1]){mark[o1]=1;mklist[nm++]=o1;}
                        if(!mark[o2]){mark[o2]=1;mklist[nm++]=o2;}
                    }
                }
                if(nm<=14){
                    for(int i=0;i<nm;i++){if(inS[mklist[i]])toggle(mklist[i]);}
                    if(deltaViol(p)==0)toggle(p);
                    for(int i=0;i<nm;i++)mark[mklist[i]]=0;
                } else { for(int i=0;i<nm;i++)mark[mklist[i]]=0; }
            }
        }
        fill();
        it++;
        if(nviol()==0){
            if(sz>bestsz){bestsz=sz;memcpy(bestS,inS,sizeof(inS));save();}
            else if(sz==bestsz){ memcpy(bestS,inS,sizeof(inS)); }
        }
    }
    fprintf(stderr,"iters %lld final %d\n",it,bestsz);
    return 0;
}
