#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

#define N 47
#define NC (N*N)
static const int PX[7]={0,0,0,0,1,2,2};
static const int PY[7]={0,1,2,3,1,0,1};
int shapes[8][7][2]; int nsh=0;
int pc[20000][7]; int np=0;
int *cp[NC]; int cpn[NC];
int owner[NC];
char placed[20000];
int cnt=0;
int plist[20000];
int bestcnt=-1; int bestlist[400];

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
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
static inline void placep(int p){ for(int i=0;i<7;i++)owner[pc[p][i]]=p; placed[p]=1; plist[cnt++]=p; }
static inline void removep(int p){ for(int i=0;i<7;i++)owner[pc[p][i]]=-1; placed[p]=0; cnt--; }
void savelist(const char*fn,int*list,int n){
    FILE*f=fopen(fn,"w");
    for(int k=0;k<n;k++){int p=list[k];for(int i=0;i<7;i++){fprintf(f,"%d %d",pc[p][i]%N,pc[p][i]/N); if(i<6)fputc(' ',f);}fputc('\n',f);}
    fclose(f);
}
void record(){ if(cnt>bestcnt){bestcnt=cnt;memcpy(bestlist,plist,sizeof(int)*cnt);savelist("/work/best.txt",bestlist,bestcnt);} }

/* ---- subregion exact cover with holes ---- */
#define SLMAX 4000
#define SNMAX (SLMAX*40)
int sL[SNMAX],sR[SNMAX],sU[SNMAX],sD[SNMAX],sC[SNMAX],sSZ[SLMAX],sCOL[SNMAX],sROW[SNMAX];
int snodes,sncols,snprim;
int srowval[SLMAX];
int scol[NC];
int sres[2000]; int sresn;
long long snodesx, slim;
int regmark[NC]; int regcells[NC]; int nreg;
int pmseen[20000]; int pmtok=0;

void sinit(int nc){
    sncols=nc;
    for(int i=0;i<=nc;i++){sL[i]=i-1;sR[i]=i+1;sU[i]=i;sD[i]=i;sSZ[i]=0;sC[i]=i;}
    sL[0]=nc;sR[nc]=0;snodes=nc+1;snprim=nc;
}
int snrowid;
void saddrow(int*cols,int len,int val){
    int first=-1;
    for(int i=0;i<len;i++){
        int c=cols[i]+1;
        int n=snodes++;
        sCOL[n]=c; sROW[n]=snrowid;
        sU[n]=sU[c]; sD[n]=c; sD[sU[c]]=n; sU[c]=n; sSZ[c]++;
        if(i==0){sL[n]=n;sR[n]=n;first=n;}
        else { sL[n]=sL[first]; sR[n]=first; sR[sL[first]]=n; sL[first]=n; }
    }
    srowval[snrowid++]=val;
}
int sprim_uncov;
void scover(int c){
    sL[sR[c]]=sL[c]; sR[sL[c]]=sR[c];
    if(c<=snprim) sprim_uncov--;
    for(int i=sD[c];i!=c;i=sD[i]) for(int j=sR[i];j!=i;j=sR[j]){
        sU[sD[j]]=sU[j]; sD[sU[j]]=sD[j]; sSZ[sCOL[j]]--;
    }
}
void suncover(int c){
    for(int i=sU[c];i!=c;i=sU[i]) for(int j=sL[i];j!=i;j=sL[j]){
        sU[sD[j]]=j; sD[sU[j]]=j; sSZ[sCOL[j]]++;
    }
    if(c<=snprim) sprim_uncov++;
    sL[sR[c]]=c; sR[sL[c]]=c;
}
int ssearch(){
    snodesx++;
    if(snodesx>slim) return 0;
    if(sprim_uncov==0) return 1;
    int best=-1,bestv=1<<30;
    for(int c=sR[0];c!=0;c=sR[c]) if(c<=snprim) if(sSZ[c]<bestv){bestv=sSZ[c];best=c;if(bestv==0)break;}
    if(best<0||sSZ[best]==0) return 0;
    int c=best;
    scover(c);
    for(int r=sD[c];r!=c;r=sD[r]){
        sres[sresn++]=sROW[r];
        for(int j=sR[r];j!=r;j=sR[j]) scover(sCOL[j]);
        if(ssearch()) return 1;
        for(int j=sL[r];j!=r;j=sL[j]) suncover(sCOL[j]);
        sresn--;
    }
    suncover(c);
    return 0;
}

int trytile(int K,long long limit){
    sinit(nreg+K);
    snrowid=0;
    pmtok++;
    /* collect placements fully inside region */
    static int regpl[20000]; int nregpl=0;
    for(int i=0;i<nreg;i++){
        int c=regcells[i];
        for(int q=0;q<cpn[c];q++){
            int p=cp[c][q];
            if(pmseen[p]==pmtok) continue;
            pmseen[p]=pmtok;
            int ok=1;
            for(int j=0;j<7;j++) if(regmark[pc[p][j]]==0){ok=0;break;}
            if(ok) regpl[nregpl++]=p;
        }
    }
    for(int q=0;q<nregpl;q++){
        int p=regpl[q];
        int cols[7]; for(int i=0;i<7;i++) cols[i]=scol[pc[p][i]];
        saddrow(cols,7,p);
    }
    int npiece=snrowid;
    for(int k=0;k<K;k++) for(int c=0;c<nreg;c++){
        int cols[2]; cols[0]=c; cols[1]=nreg+k;
        saddrow(cols,2,-1);
    }
    sprim_uncov=nreg; snodesx=0; slim=limit; sresn=0;
    if(ssearch()){
        int on=0;
        for(int i=0;i<sresn;i++){int v=srowval[sres[i]]; if(v>=0) sres[on++]=v;}
        sresn=on;
        return 1;
    }
    return 0;
}

int main(int argc,char**argv){
    double tl=argc>1?atof(argv[1]):30.0;
    if(argc>2) rs=strtoull(argv[2],0,10)*2654435761ULL+88172645463325252ULL;
    genshapes(); genplacements();
    for(int i=0;i<NC;i++) owner[i]=-1;
    FILE*f=fopen("/work/init.txt","r");
    if(f){
        char line[512];
        while(fgets(line,sizeof line,f)){
            int v[14]; int k=0; char*tok=strtok(line," \n");
            while(tok&&k<14){v[k++]=atoi(tok);tok=strtok(NULL," \n");}
            if(k<14)continue;
            int cells[7]; for(int i=0;i<7;i++)cells[i]=v[2*i+1]*N+v[2*i];
            int found=-1;
            for(int q=0;q<cpn[cells[0]];q++){
                int p=cp[cells[0]][q]; int eq=1;
                for(int i=0;i<7;i++){int c=cells[i];int has=0;for(int j=0;j<7;j++)if(pc[p][j]==c){has=1;break;} if(!has){eq=0;break;}}
                if(eq){found=p;break;}
            }
            if(found>=0 && !placed[found]) placep(found);
        }
        fclose(f);
    }
    fprintf(stderr,"init cnt=%d\n",cnt);
    /* greedy add */
    {int ord[20000]; for(int i=0;i<np;i++)ord[i]=i;
     for(int i=np-1;i>0;i--){int j=rndi(i+1);int t=ord[i];ord[i]=ord[j];ord[j]=t;}
     int added=1;
     while(added){added=0;
       for(int q=0;q<np;q++){int p=ord[q]; if(placed[p])continue;
         int ok=1; for(int i=0;i<7;i++) if(owner[pc[p][i]]>=0){ok=0;break;}
         if(ok){placep(p);added=1;}}
     }}
    int base[400]; int nbase=cnt; memcpy(base,plist,sizeof(int)*cnt);
    fprintf(stderr,"after greedy cnt=%d\n",cnt);
    record();
    for(int trial=0;trial<200000;trial++){
        while(cnt>0) removep(plist[cnt-1]);
        for(int i=0;i<nbase;i++) placep(base[i]);
        static int cells[NC]; for(int i=0;i<NC;i++)cells[i]=i;
        for(int i=NC-1;i>0;i--){int j=rndi(i+1);int t=cells[i];cells[i]=cells[j];cells[j]=t;}
        for(int q=0;q<NC;q++){int c=cells[q]; if(owner[c]>=0)continue;
            int cand[400]; int ncand=0;
            for(int z=0;z<cpn[c];z++){int p=cp[c][z]; if(placed[p])continue;
                int ok=1; for(int i=0;i<7;i++) if(owner[pc[p][i]]>=0){ok=0;break;}
                if(ok)cand[ncand++]=p;}
            if(ncand>0){int p=cand[rndi(ncand)]; placep(p);}
        }
        if(cnt>bestcnt) record();
    }
    fprintf(stderr,"after trials best=%d\n",bestcnt);
    clock_t t0=clock();
    long long moves=0, applied=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
        moves++;
        int w=8+rndi(17), h=8+rndi(17);
        int x0=rndi(N-w+1), y0=rndi(N-h+1);
        for(int i=0;i<nreg;i++) regmark[regcells[i]]=0;
        nreg=0;
        for(int y=y0;y<y0+h;y++)for(int x=x0;x<x0+w;x++){int c=y*N+x; regmark[c]=1; regcells[nreg++]=c;}
        int rem[600]; int nrem=0;
        for(int y=y0;y<y0+h;y++)for(int x=x0;x<x0+w;x++){
            int o=owner[y*N+x];
            if(o>=0){int seen=0;for(int i=0;i<nrem;i++)if(rem[i]==o){seen=1;break;} if(!seen)rem[nrem++]=o;}
        }
        if(nrem==0){ for(int i=0;i<nreg;i++) regmark[regcells[i]]=0; nreg=0; continue; }
        for(int i=0;i<nrem;i++){
            int p=rem[i];
            removep(p);
            for(int j=0;j<7;j++){int c=pc[p][j]; if(regmark[c]==0){regmark[c]=2;regcells[nreg++]=c;} else regmark[c]=2;}
        }
        int nn=0;
        for(int i=0;i<nreg;i++){int c=regcells[i]; if(regmark[c]>=1){scol[c]=nn; regcells[nn++]=c;} }
        nreg=nn;
        int h0=nreg-7*nrem;
        int done=0;
        for(int K=h0%7;K<=h0;K+=7){
            if(trytile(K,6000)){ done=1; break; }
        }
        if(done){
            applied++;
            for(int i=0;i<sresn;i++) placep(sres[i]);
            if(cnt>bestcnt) record();
        } else {
            for(int i=0;i<nrem;i++) placep(rem[i]);
        }
        for(int i=0;i<nreg;i++) regmark[regcells[i]]=0;
        nreg=0;
        if((moves&0x3ffff)==0) fprintf(stderr,"moves=%lld applied=%lld cnt=%d best=%d\n",moves,applied,cnt,bestcnt);
    }
    fprintf(stderr,"done moves=%lld applied=%lld best=%d\n",moves,applied,bestcnt);
    if(bestcnt>0) savelist("/work/best.txt",bestlist,bestcnt);
    return 0;
}
