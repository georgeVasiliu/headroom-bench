#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 47
#define NC (N*N)
static const int PX[7]={0,0,0,0,1,2,2};
static const int PY[7]={0,1,2,3,1,0,1};

int shapes[8][7][2]; int nsh=0;
int pc[20000][7]; int np=0;
int *cp[NC]; int cpn[NC];
int owner[NC];
char placed[20000];
int pos[20000];
int curlist[20000];
int cnt=0, bestcnt=-1;
int bestlist[400];

static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long rnd(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static inline double rndf(){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }

void genshapes(){
    int cur[7][2]; for(int i=0;i<7;i++){cur[i][0]=PX[i];cur[i][1]=PY[i];}
    for(int r=0;r<4;r++){
        for(int i=0;i<7;i++){int a=cur[i][0],b=cur[i][1];cur[i][0]=b;cur[i][1]=-a;}
        for(int refl=0;refl<2;refl++){
            int t[7][2];
            for(int i=0;i<7;i++){t[i][0]=refl?-cur[i][0]:cur[i][0];t[i][1]=cur[i][1];}
            int mx=100,my=100; for(int i=0;i<7;i++){if(t[i][0]<mx)mx=t[i][0];if(t[i][1]<my)my=t[i][1];}
            int u[7][2]; for(int i=0;i<7;i++){u[i][0]=t[i][0]-mx;u[i][1]=t[i][1]-my;}
            for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(u[j][0]<u[i][0]||(u[j][0]==u[i][0]&&u[j][1]<u[i][1])){int a=u[i][0],b=u[i][1];u[i][0]=u[j][0];u[i][1]=u[j][1];u[j][0]=a;u[j][1]=b;}
            int dup=0;
            for(int s=0;s<nsh;s++){int eq=1;for(int i=0;i<7;i++)if(shapes[s][i][0]!=u[i][0]||shapes[s][i][1]!=u[i][1]){eq=0;break;} if(eq){dup=1;break;}}
            if(!dup){for(int i=0;i<7;i++){shapes[nsh][i][0]=u[i][0];shapes[nsh][i][1]=u[i][1];}nsh++;}
        }
    }
}
void genplacements(){
    for(int i=0;i<NC;i++){cp[i]=malloc(sizeof(int)*300);cpn[i]=0;}
    for(int s=0;s<nsh;s++){
        int w=0,h=0; for(int i=0;i<7;i++){if(shapes[s][i][0]>w)w=shapes[s][i][0];if(shapes[s][i][1]>h)h=shapes[s][i][1];}
        for(int ox=0;ox+w<N;ox++)for(int oy=0;oy+h<N;oy++){
            for(int i=0;i<7;i++) pc[np][i]=(oy+shapes[s][i][1])*N+(ox+shapes[s][i][0]);
            for(int i=0;i<7;i++) cp[pc[np][i]][cpn[pc[np][i]]++]=np;
            np++;
        }
    }
}
static inline void placep(int p){
    for(int i=0;i<7;i++) owner[pc[p][i]]=p;
    placed[p]=1; pos[p]=cnt; curlist[cnt++]=p;
}
static inline void removep(int p){
    for(int i=0;i<7;i++) owner[pc[p][i]]=-1;
    placed[p]=0; int k=pos[p]; curlist[k]=curlist[--cnt]; pos[curlist[k]]=k;
}
int conflicts[400];
int nconf;
static inline void findconf(int p){
    nconf=0;
    for(int i=0;i<7;i++){int o=owner[pc[p][i]]; if(o>=0){int seen=0;for(int j=0;j<nconf;j++)if(conflicts[j]==o){seen=1;break;} if(!seen)conflicts[nconf++]=o;}}
}
void savelist(const char*fn,int*list,int n){
    FILE*f=fopen(fn,"w");
    for(int k=0;k<n;k++){int p=list[k];for(int i=0;i<7;i++){fprintf(f,"%d %d",pc[p][i]%N,pc[p][i]/N); if(i<6)fputc(' ',f);}fputc('\n',f);}
    fclose(f);
}
void record(){
    if(cnt>bestcnt){bestcnt=cnt;memcpy(bestlist,curlist,sizeof(int)*cnt);savelist("/work/best.txt",bestlist,bestcnt);}
}
int main(int argc,char**argv){
    double tl=argc>1?atof(argv[1]):30.0;
    unsigned long long seed=argc>2?strtoull(argv[2],0,10):12345;
    rngstate=seed*2654435761ULL+88172645463325252ULL;
    genshapes(); genplacements();
    fprintf(stderr,"nsh=%d np=%d\n",nsh,np);
    clock_t t0=clock();
    int restart=0;
    double T=atof(getenv("TT")?getenv("TT"):"0.35");
    while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
        restart++;
        memset(owner,-1,sizeof(owner)); memset(placed,0,sizeof(placed)); cnt=0;
        static int order[20000];
        for(int i=0;i<np;i++)order[i]=i;
        for(int i=np-1;i>0;i--){int j=rndi(i+1);int t=order[i];order[i]=order[j];order[j]=t;}
        for(int k=0;k<np;k++){int p=order[k];findconf(p);if(nconf==0)placep(p);}
        if(cnt>bestcnt)record();
        int sincebest=0;
        while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
            int r=rndi(1000);
            if(r<5){ if(cnt>0){ removep(curlist[rndi(cnt)]); } }
            else {
                int p=rndi(np);
                findconf(p);
                int delta=1-nconf;
                if(delta>=0){ for(int j=0;j<nconf;j++)removep(conflicts[j]); placep(p); }
                else if(rndf()<exp((double)delta/T)){ for(int j=0;j<nconf;j++)removep(conflicts[j]); placep(p);}
            }
            if(cnt>bestcnt){ record(); sincebest=0; } else sincebest++;
            if(sincebest>500000){break;}
        }
        if(cnt>bestcnt)record();
        if(bestcnt>=315)break;
    }
    fprintf(stderr,"restart %d BEST %d\n",restart,bestcnt);
    if(bestcnt>0)savelist("/work/best.txt",bestlist,bestcnt);
    return 0;
}
