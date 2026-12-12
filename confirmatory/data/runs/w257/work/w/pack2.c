#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXP 40000
#define WMAX 22

static int SH[8][7][2];
static int nsh;
static int pcells[MAXP][7];
static int np;
static int plist_start[NC+1];
static int plist[MAXP*7];

static int occ[NC];          /* 0 free, 1 used */
static int stackp[400], nplaced;
static int best_n = -1;
static int best[400][7];
static unsigned long long rngstate = 88172645463325252ULL;
static double tstart; static double gtl=10.0;
static long nodes = 0, node_limit = 0;

static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }
static unsigned long long xr(void){
    rngstate ^= rngstate<<13; rngstate ^= rngstate>>7; rngstate ^= rngstate<<17;
    return rngstate;
}
static int rnd(int m){ return m<=0?0:(int)(xr()%(unsigned long long)m); }

static void build_shapes(void){
    int base[7][2] = {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int seen[8][7][2]; int ns=0; int cur[7][2];
    for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
    for(int r=0;r<4;r++){
        for(int f=0;f<2;f++){
            int t[7][2];
            for(int i=0;i<7;i++){ t[i][0]= f? -cur[i][0]:cur[i][0]; t[i][1]=cur[i][1]; }
            int mx=1000,my=1000;
            for(int i=0;i<7;i++){ if(t[i][0]<mx)mx=t[i][0]; if(t[i][1]<my)my=t[i][1]; }
            for(int i=0;i<7;i++){ t[i][0]-=mx; t[i][1]-=my; }
            for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
                if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){
                    int a=t[i][0],b=t[i][1]; t[i][0]=t[j][0]; t[i][1]=t[j][1]; t[j][0]=a; t[j][1]=b;}
            int dup=0;
            for(int k=0;k<ns;k++){ int same=1;
                for(int i=0;i<7;i++) if(seen[k][i][0]!=t[i][0]||seen[k][i][1]!=t[i][1]){same=0;break;}
                if(same){dup=1;break;} }
            if(!dup){ for(int i=0;i<7;i++){seen[ns][i][0]=t[i][0];seen[ns][i][1]=t[i][1];} ns++; }
        }
        int t2[7][2];
        for(int i=0;i<7;i++){ t2[i][0]=cur[i][1]; t2[i][1]=-cur[i][0]; }
        memcpy(cur,t2,sizeof(t2));
    }
    nsh=ns;
    for(int k=0;k<nsh;k++)for(int i=0;i<7;i++){SH[k][i][0]=seen[k][i][0];SH[k][i][1]=seen[k][i][1];}
}

static int build_placements(void){
    np=0;
    for(int k=0;k<nsh;k++){
        int w=0,h=0;
        for(int i=0;i<7;i++){ if(SH[k][i][0]>w)w=SH[k][i][0]; if(SH[k][i][1]>h)h=SH[k][i][1]; }
        w++;h++;
        for(int dx=0;dx+w<=N;dx++)for(int dy=0;dy+h<=N;dy++){
            if(np>=MAXP) return 0;
            for(int i=0;i<7;i++) pcells[np][i]=(dy+SH[k][i][1])*N+dx+SH[k][i][0];
            np++;
        }
    }
    int cnt[NC]; memset(cnt,0,sizeof(cnt));
    for(int p=0;p<np;p++)for(int i=0;i<7;i++)cnt[pcells[p][i]]++;
    int s=0;
    for(int c=0;c<NC;c++){plist_start[c]=s;s+=cnt[c];}
    plist_start[NC]=s;
    int fill[NC]; memcpy(fill,plist_start,sizeof(fill));
    for(int p=0;p<np;p++)for(int i=0;i<7;i++)plist[fill[pcells[p][i]]++]=p;
    return 1;
}

static int feasible(int p){ for(int i=0;i<7;i++) if(occ[pcells[p][i]]) return 0; return 1; }
static void put(int p){ for(int i=0;i<7;i++) occ[pcells[p][i]]=1; }
static void take(int p){ for(int i=0;i<7;i++) occ[pcells[p][i]]=0; }

static void save_best(void){
    FILE *f=fopen("/work/solution.txt","w");
    if(!f) return;
    for(int i=0;i<best_n;i++)
        for(int j=0;j<7;j++) fprintf(f,"%d %d%s", best[i][j]%N, best[i][j]/N, j==6?"\n":" ");
    fclose(f);
}
static void consider(void){
    if(nplaced>best_n){
        best_n=nplaced;
        for(int i=0;i<nplaced;i++) memcpy(best[i],pcells[stackp[i]],sizeof(pcells[0]));
        save_best();
    }
}

/* ---------- greedy variants ---------- */
static int fc[NC];
static int stamp[MAXP]; static int stamptok=0;

static void recompute_fc(void){
    for(int c=0;c<NC;c++) fc[c]=plist_start[c+1]-plist_start[c];
}

/* place piece p, updating fc of affected cells */
static void put_update(int p){
    stamptok++;
    put(p);
    for(int i=0;i<7;i++){
        int c=pcells[p][i];
        for(int k=plist_start[c];k<plist_start[c+1];k++){
            int q=plist[k];
            if(stamp[q]==stamptok) continue;
            stamp[q]=stamptok;
            int over=0;
            for(int j=0;j<7;j++) if(occ[pcells[q][j]]){over=1;break;}
            if(over) for(int j=0;j<7;j++){ int d=pcells[q][j]; if(!occ[d]) fc[d]--; }
        }
    }
}

static int choose_best_at(int c){
    int bestsc=-1000000,bestp=-1,ties=0;
    for(int k=plist_start[c];k<plist_start[c+1];k++){
        int p=plist[k];
        if(!feasible(p)) continue;
        int sc=rnd(9);
        for(int j=0;j<7;j++){
            int cc=pcells[p][j], x=cc%N, y=cc/N;
            if(x>0&&occ[cc-1])sc+=2;
            if(x<N-1&&occ[cc+1])sc+=2;
            if(y>0&&occ[cc-N])sc+=2;
            if(y<N-1&&occ[cc+N])sc+=2;
        }
        if(sc>bestsc){bestsc=sc;bestp=p;ties=1;}
        else if(sc==bestsc){ties++; if(rnd(ties)==0)bestp=p;}
    }
    return bestp;
}

static void greedy_mrv(void){
    memset(occ,0,sizeof(occ)); nplaced=0; recompute_fc();
    for(;;){
        int bc=-1,bf=1000000;
        for(int c=0;c<NC;c++){
            if(occ[c]) continue;
            if(fc[c]<bf){bf=fc[c];bc=c;if(bf==0)break;}
        }
        if(bc<0) break;
        if(bf==0){ occ[bc]=1; continue; }   /* dead cell, leave as hole */
        int p=choose_best_at(bc);
        if(p<0){ occ[bc]=1; continue; }
        put_update(p); stackp[nplaced++]=p;
    }
    consider();
}

static void greedy_order(int colmajor){
    memset(occ,0,sizeof(occ)); nplaced=0;
    for(int i=0;i<NC;i++){
        int c = colmajor ? (i%N)*N + i/N : i;
        if(occ[c]) continue;
        int p=choose_best_at(c);
        if(p<0) continue;
        put(p); stackp[nplaced++]=p;
    }
    consider();
}

/* ---------- window exact re-optimization ---------- */
#define WPMAX 6000
static int ww,wh,wx0,wy0;
static char wstate[WMAX*WMAX];       /* 0 free, 1 used/blocked */
static int wc_[WPMAX][7];
static int wn_;
static int wstart[WMAX*WMAX+1], wlist[WPMAX*7];
static int wcnt, wbest, wnodes_lim;
static int wsel[80][7], wsel_n, wbestsel[80][7], wbestsel_n;

static void wdfs(int idx,int avail){
    if(wcnt + avail/7 <= wbest) return;
    if(nodes++ > node_limit) return;
    if((nodes & 4095)==0 && now()-tstart>gtl) { nodes = node_limit+1; return; }
    int tot=ww*wh;
    while(idx<tot && wstate[idx]) idx++;
    if(idx>=tot){
        if(wcnt>wbest){ wbest=wcnt; wbestsel_n=wsel_n;
            for(int i=0;i<wsel_n;i++) memcpy(wbestsel[i],wsel[i],sizeof(wsel[0])); }
        return;
    }
    int tried=0;
    for(int k=wstart[idx];k<wstart[idx+1];k++){
        int p=wlist[k]; int ok=1;
        for(int j=0;j<7;j++) if(wstate[wc_[p][j]]){ok=0;break;}
        if(!ok) continue;
        for(int j=0;j<7;j++) wstate[wc_[p][j]]=1;
        wcnt++; memcpy(wsel[wsel_n++],wc_[p],sizeof(wc_[0]));
        wdfs(idx+1,avail-7);
        wsel_n--; wcnt--;
        for(int j=0;j<7;j++) wstate[wc_[p][j]]=0;
        tried++;
        if(nodes>node_limit) return;
    }
    /* leave idx as a hole */
    wstate[idx]=1;
    wdfs(idx+1,avail-1);
    wstate[idx]=0;
}

/* returns number of pieces found in window; fills wbestsel */
static int solve_window(int x0,int y0,int w,int h,int seed_ok){
    ww=w; wh=h; wx0=x0; wy0=y0;
    int tot=w*h;
    for(int i=0;i<tot;i++){
        int x=x0+i%w, y=y0+i/w;
        wstate[i]= occ[y*N+x]?1:0;
    }
    wn_=0;
    for(int k=0;k<nsh;k++){
        int sw=0,sh=0;
        for(int i=0;i<7;i++){ if(SH[k][i][0]>sw)sw=SH[k][i][0]; if(SH[k][i][1]>sh)sh=SH[k][i][1]; }
        sw++;sh++;
        if(sw>w||sh>h) continue;
        for(int dx=0;dx+sw<=w;dx++)for(int dy=0;dy+sh<=h;dy++){
            if(wn_>=WPMAX) return -1;
            for(int i=0;i<7;i++) wc_[wn_][i]=(dy+SH[k][i][1])*w + dx+SH[k][i][0];
            wn_++;
        }
    }
    int cnt[WMAX*WMAX]; memset(cnt,0,sizeof(int)*tot);
    for(int p=0;p<wn_;p++)for(int i=0;i<7;i++)cnt[wc_[p][i]]++;
    int s=0;
    for(int c=0;c<tot;c++){wstart[c]=s;s+=cnt[c];}
    wstart[tot]=s;
    int fill[WMAX*WMAX]; memcpy(fill,wstart,sizeof(int)*tot);
    for(int p=0;p<wn_;p++)for(int i=0;i<7;i++)wlist[fill[wc_[p][i]]++]=p;
    wcnt=0; wbest=0; wsel_n=0; wbestsel_n=0;
    int avail=0;
    for(int i=0;i<tot;i++) if(!wstate[i]) avail++;
    wdfs(0,avail);
    return wbest;
}

/* ---------- main ---------- */
static void load_existing(void){
    FILE *f=fopen("/work/solution.txt","r");
    if(!f) return;
    memset(occ,0,sizeof(occ)); nplaced=0;
    char line[512];
    while(fgets(line,sizeof(line),f)){
        int v[14],k=0; char *p=line;
        while(k<14){
            while(*p==' '||*p=='\t')p++;
            if(*p<'0'||*p>'9') break;
            int val=0; while(*p>='0'&&*p<='9'){val=val*10+(*p-'0');p++;}
            v[k++]=val;
        }
        if(k<14) continue;
        if(nplaced>=390) break;
        for(int i=0;i<7;i++) best[nplaced][i]=v[2*i+1]*N+v[2*i];
        nplaced++;
    }
    fclose(f);
    /* validate: all cells free & pieces are copies */
    int ok=1;
    for(int i=0;i<nplaced&&ok;i++){
        for(int j=0;j<7;j++){ int c=best[i][j]; if(occ[c]){ok=0;break;} occ[c]=1; }
    }
    if(!ok){ nplaced=0; memset(occ,0,sizeof(occ)); }
    /* normalize cells ordering */
    for(int i=0;i<nplaced;i++){
        for(int a=0;a<7;a++)for(int b=a+1;b<7;b++){
            int ka=(best[i][a]%N)*64+best[i][a]/N, kb=(best[i][b]%N)*64+best[i][b]/N;
            if(kb<ka){int t=best[i][a];best[i][a]=best[i][b];best[i][b]=t;}
        }
    }
    best_n=nplaced;
}

int main(int argc,char**argv){
    double tl = argc>1? atof(argv[1]) : 10.0;
    double fr_greedy = argc>2? atof(argv[2]) : 0.2;
    tstart=now(); gtl=tl;
    build_shapes();
    if(!build_placements()){ printf("toomany\n"); return 1; }
    load_existing();
    printf("loaded %d\n",best_n); fflush(stdout);

    /* greedy phase */
    int it=0;
    while(now()-tstart < tl*fr_greedy){
        if(rnd(3)==0) greedy_order(rnd(2));
        else greedy_mrv();
        it++;
    }
    printf("greedy runs %d best %d\n",it,best_n); fflush(stdout);

    /* window improvement phase */
    int cur[400][7], curn;
    curn=best_n;
    for(int i=0;i<best_n;i++) memcpy(cur[i],best[i],sizeof(best[0]));
    long rounds=0;
    while(now()-tstart<tl){
        memset(occ,0,sizeof(occ)); nplaced=0;
        int okall=1;
        for(int i=0;i<curn;i++){
            int c0=cur[i][0], pid=-1;
            for(int k=plist_start[c0];k<plist_start[c0+1];k++){
                int q=plist[k],same=1;
                for(int j=0;j<7;j++) if(pcells[q][j]!=cur[i][j]){same=0;break;}
                if(same){pid=q;break;}
            }
            if(pid<0){okall=0;break;}
            put(pid); stackp[nplaced++]=pid;
        }
        if(!okall){ printf("mapfail\n"); break; }
        int w=14+rnd(9); if(w>WMAX)w=WMAX;
        int h=14+rnd(9); if(h>WMAX)h=WMAX;
        int x0=rnd(N-w+1), y0=rnd(N-h+1);
        /* remove pieces intersecting window */
        int kept[400],kn=0;
        for(int i=0;i<nplaced;i++){
            int p=stackp[i],hit=0;
            for(int j=0;j<7;j++){
                int c=pcells[p][j],x=c%N,y=c/N;
                if(x>=x0&&x<x0+w&&y>=y0&&y<y0+h){hit=1;break;}
            }
            if(hit) take(p); else kept[kn++]=p;
        }
        nplaced=kn; for(int i=0;i<kn;i++) stackp[i]=kept[i];
        int base=nplaced;
        /* window free cells = those not occupied by kept pieces (window solve reads occ) */
        node_limit = nodes + 1500000;
        int got=solve_window(x0,y0,w,h,1);
        if(got>=0){
            for(int i=0;i<wbestsel_n;i++){
                int cells[7];
                for(int j=0;j<7;j++){
                    int li=wbestsel[i][j];
                    cells[j]=(y0+li/w)*N + (x0+li%w);
                }
                /* find placement id */
                int c0=cells[0],pid=-1;
                for(int k=plist_start[c0];k<plist_start[c0+1];k++){
                    int q=plist[k],same=1;
                    for(int j=0;j<7;j++) if(pcells[q][j]!=cells[j]){same=0;break;}
                    if(same){pid=q;break;}
                }
                if(pid<0){ continue; }
                put(pid); stackp[nplaced++]=pid;
            }
        }
        consider();
        if(nplaced>=curn){
            curn=nplaced;
            for(int i=0;i<nplaced;i++) memcpy(cur[i],pcells[stackp[i]],sizeof(pcells[0]));
        }
        rounds++;
        if((rounds%25)==0){ greedy_mrv(); }
    }
    printf("rounds %ld best %d\n",rounds,best_n);
    if(best_n>0) save_best();
    return 0;
}
