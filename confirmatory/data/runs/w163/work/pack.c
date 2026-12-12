#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define PS 7
#define MAXP 20000

static int np=0;
static int pl[MAXP][PS];
static int cl[NC][80];
static int cln[NC];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>16); }

static int cover[NC];
static int blocked[MAXP];
static int curlist[MAXP], ncur;
static int insp[MAXP];

static int bestcount=0;

static int shapes[8][PS][2];
static int nshapes=0;

static void norm(int s[PS][2], int out[PS][2]){
    int mx=1000,my=1000,i;
    for(i=0;i<PS;i++){ if(s[i][0]<mx)mx=s[i][0]; if(s[i][1]<my)my=s[i][1]; }
    for(i=0;i<PS;i++){ out[i][0]=s[i][0]-mx; out[i][1]=s[i][1]-my; }
}
static int same(int a[PS][2],int b[PS][2]){
    int ca[PS],cb[PS],i,j,t;
    for(i=0;i<PS;i++){ca[i]=a[i][0]*100+a[i][1];cb[i]=b[i][0]*100+b[i][1];}
    for(i=0;i<PS;i++)for(j=i+1;j<PS;j++){if(ca[j]<ca[i]){t=ca[i];ca[i]=ca[j];ca[j]=t;}if(cb[j]<cb[i]){t=cb[i];cb[i]=cb[j];cb[j]=t;}}
    for(i=0;i<PS;i++) if(ca[i]!=cb[i]) return 0;
    return 1;
}
static void addshape(int s[PS][2]){
    int o[PS][2],i;
    norm(s,o);
    for(i=0;i<nshapes;i++) if(same(shapes[i],o)) return;
    for(i=0;i<PS;i++){shapes[nshapes][i][0]=o[i][0];shapes[nshapes][i][1]=o[i][1];}
    nshapes++;
}
static void genshapes(void){
    int base[PS][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int cur[PS][2],tmp[PS][2],mir[PS][2],i,r;
    for(i=0;i<PS;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
    for(r=0;r<4;r++){
        for(i=0;i<PS;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}
        for(i=0;i<PS;i++){cur[i][0]=tmp[i][0];cur[i][1]=tmp[i][1];}
        addshape(cur);
        for(i=0;i<PS;i++){mir[i][0]=-cur[i][0];mir[i][1]=cur[i][1];}
        addshape(mir);
    }
}
static void genplacements(void){
    int s,i,dx,dy,bw,bh;
    for(s=0;s<nshapes;s++){
        bw=0;bh=0;
        for(i=0;i<PS;i++){ if(shapes[s][i][0]>bw)bw=shapes[s][i][0]; if(shapes[s][i][1]>bh)bh=shapes[s][i][1]; }
        for(dx=0;dx+bw<N;dx++)for(dy=0;dy+bh<N;dy++){
            for(i=0;i<PS;i++){ int x=shapes[s][i][0]+dx,y=shapes[s][i][1]+dy; pl[np][i]=y*N+x; }
            np++;
        }
    }
    for(i=0;i<NC;i++) cln[i]=0;
    for(s=0;s<np;s++) for(i=0;i<PS;i++){ int c=pl[s][i]; cl[c][cln[c]++]=s; }
}
static void clearall(void){
    int i;
    for(i=0;i<NC;i++) cover[i]=0;
    for(i=0;i<np;i++){ blocked[i]=0; insp[i]=0; }
    ncur=0;
}
static inline void addp(int p){
    int i,k; curlist[ncur++]=p; insp[p]=1;
    for(i=0;i<PS;i++){ int c=pl[p][i]; cover[c]++; for(k=0;k<cln[c];k++) blocked[cl[c][k]]++; }
}
static inline void remp(int p){
    int i,k; if(!insp[p]) return; insp[p]=0;
    for(i=0;i<ncur;i++) if(curlist[i]==p){ curlist[i]=curlist[--ncur]; break; }
    for(i=0;i<PS;i++){ int c=pl[p][i]; cover[c]--; for(k=0;k<cln[c];k++) blocked[cl[c][k]]--; }
}

static int ucells[NC];
static void greedyfill(int sample){
    int iter;
    for(iter=0;iter<3000;iter++){
        int nu=0,i,c,tries;
        for(c=0;c<NC;c++) if(!cover[c]) ucells[nu++]=c;
        if(nu==0) break;
        int bestc=-1,bestn=100000;
        int sm = sample<nu?sample:nu;
        for(tries=0;tries<sm;tries++){
            int cc=ucells[rnd()%nu];
            int cnt=0,k;
            for(k=0;k<cln[cc];k++) if(blocked[cl[cc][k]]==0) cnt++;
            if(cnt>0 && cnt<bestn){ bestn=cnt; bestc=cc; }
        }
        if(bestc<0){
            int found=0;
            for(i=0;i<nu;i++){
                c=ucells[i]; int cnt=0,k;
                for(k=0;k<cln[c];k++) if(blocked[cl[c][k]]==0) cnt++;
                if(cnt>0){ bestc=c; found=1; break; }
            }
            if(!found) break;
        }
        {
            int cand[80],nc=0,k;
            for(k=0;k<cln[bestc];k++) if(blocked[cl[bestc][k]]==0) cand[nc++]=cl[bestc][k];
            addp(cand[rnd()%nc]);
        }
    }
}

static int sol[MAXP], nsol;
static void savebest(void){
    FILE*f=fopen("best_tmp.txt","w");
    int i,j;
    for(i=0;i<nsol;i++){
        int p=sol[i];
        for(j=0;j<PS;j++){ fprintf(f,"%d %d%s", pl[p][j]%N, pl[p][j]/N, j==PS-1?"\n":" "); }
    }
    fclose(f);
}
static void snapshot(void){ int i; nsol=ncur; for(i=0;i<ncur;i++) sol[i]=curlist[i]; }
static void restore(void){ int i; clearall(); for(i=0;i<nsol;i++) addp(sol[i]); }

int main(int argc,char**argv){
    double tlim = argc>1? atof(argv[1]) : 30.0;
    unsigned seed = argc>2? (unsigned)atoi(argv[2]) : 12345;
    rs ^= ((unsigned long long)seed*2654435761ULL)|1;
    clock_t t0=clock();
    genshapes(); genplacements();
    fprintf(stderr,"shapes=%d placements=%d\n",nshapes,np);
    int it=0, sinceimp=0;
    clearall(); greedyfill(400); snapshot();
    int cnt=ncur;
    while(1){
        double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
        if(el>tlim) break;
        if(cnt>bestcount){ bestcount=cnt; savebest(); sinceimp=0; }
        else sinceimp++;
        if(sinceimp>4000){ /* restart */
            clearall(); greedyfill(400); snapshot(); cnt=ncur; sinceimp=0; it++;
            continue;
        }
        int R = 2 + rnd()%7;
        int cx = rnd()%N, cy = rnd()%N;
        int removed[400],nr=0;
        if(rnd()%4==0){
            /* scattered removal */
            int k = 2 + rnd()%6;
            for(int t=0;t<k && ncur>0;t++){ removed[nr++]=curlist[rnd()%ncur]; }
            /* dedupe not needed; remp handles */
            for(int i=0;i<nr;i++) remp(removed[i]);
        } else {
            for(int i=0;i<ncur;i++){
                int p=curlist[i], hit=0;
                for(int j=0;j<PS;j++){ int x=pl[p][j]%N,y=pl[p][j]/N; if(abs(x-cx)<=R&&abs(y-cy)<=R){hit=1;break;} }
                if(hit) removed[nr++]=p;
            }
            for(int i=0;i<nr;i++) remp(removed[i]);
        }
        greedyfill(80);
        if(ncur>=cnt){ cnt=ncur; snapshot(); }
        else { restore(); }
    }
    if(nsol>bestcount){ bestcount=nsol; savebest(); }
    fprintf(stderr,"best=%d iters=%d\n",bestcount,it);
    return 0;
}
