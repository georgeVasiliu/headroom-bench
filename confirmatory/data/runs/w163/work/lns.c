#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define NC (N*N)
#define PS 7
#define MAXP 17000
static int pl[MAXP][PS];
static int np=0;
static int cl[NC][64]; static int cln[NC];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>16); }
static int shapes[8][PS][2]; static int nshapes=0;
static int pidx[8][N][N];
static void norm(int s[PS][2],int o[PS][2]){int mx=99,my=99,i;for(i=0;i<PS;i++){if(s[i][0]<mx)mx=s[i][0];if(s[i][1]<my)my=s[i][1];}for(i=0;i<PS;i++){o[i][0]=s[i][0]-mx;o[i][1]=s[i][1]-my;}}
static int same(int a[PS][2],int b[PS][2]){int ca[PS],cb[PS],i,j,t;for(i=0;i<PS;i++){ca[i]=a[i][0]*100+a[i][1];cb[i]=b[i][0]*100+b[i][1];}for(i=0;i<PS;i++)for(j=i+1;j<PS;j++){if(ca[j]<ca[i]){t=ca[i];ca[i]=ca[j];ca[j]=t;}if(cb[j]<cb[i]){t=cb[i];cb[i]=cb[j];cb[j]=t;}}for(i=0;i<PS;i++)if(ca[i]!=cb[i])return 0;return 1;}
static void addshape(int s[PS][2]){int o[PS][2],i;norm(s,o);for(i=0;i<nshapes;i++)if(same(shapes[i],o))return;for(i=0;i<PS;i++){shapes[nshapes][i][0]=o[i][0];shapes[nshapes][i][1]=o[i][1];}nshapes++;}
static void gens(void){int b[PS][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};int c[PS][2],t[PS][2],m[PS][2],i,r;for(i=0;i<PS;i++){c[i][0]=b[i][0];c[i][1]=b[i][1];}for(r=0;r<4;r++){for(i=0;i<PS;i++){t[i][0]=c[i][1];t[i][1]=-c[i][0];}for(i=0;i<PS;i++){c[i][0]=t[i][0];c[i][1]=t[i][1];}addshape(c);for(i=0;i<PS;i++){m[i][0]=-c[i][0];m[i][1]=c[i][1];}addshape(m);}}
static void genpl(void){int s,i,dx,dy,bw,bh;for(s=0;s<8;s++)for(dx=0;dx<N;dx++)for(dy=0;dy<N;dy++)pidx[s][dx][dy]=-1;for(s=0;s<nshapes;s++){bw=0;bh=0;for(i=0;i<PS;i++){if(shapes[s][i][0]>bw)bw=shapes[s][i][0];if(shapes[s][i][1]>bh)bh=shapes[s][i][1];}for(dx=0;dx+bw<N;dx++)for(dy=0;dy+bh<N;dy++){for(i=0;i<PS;i++)pl[np][i]=(shapes[s][i][1]+dy)*N+shapes[s][i][0]+dx;pidx[s][dx][dy]=np;np++;}}for(i=0;i<NC;i++)cln[i]=0;for(s=0;s<np;s++)for(i=0;i<PS;i++){int c=pl[s][i];cl[c][cln[c]++]=s;}}

static int cover[NC];
static int placed[MAXP];
static int curlist[MAXP], ncur;
static int stamp[MAXP], stmp=0;
static int wcl[NC][64], wcln[NC];
static int cand[MAXP], ncand, cblocked[MAXP];
static int win[NC], nwin;

static void addp(int p){ placed[p]=1; curlist[ncur++]=p; for(int i=0;i<PS;i++) cover[pl[p][i]]++; }
static void remp(int p){ placed[p]=0; for(int i=0;i<ncur;i++) if(curlist[i]==p){curlist[i]=curlist[--ncur];break;} for(int i=0;i<PS;i++) cover[pl[p][i]]--; }

static void refill(int x0,int y0,int x1,int y1,int sample){
    /* collect candidates fully inside window */
    stmp++; ncand=0; nwin=0;
    for(int y=y0;y<=y1;y++)for(int x=x0;x<=x1;x++){ int c=y*N+x; win[nwin++]=c; wcln[c]=0; }
    for(int wi=0;wi<nwin;wi++){
        int c=win[wi];
        for(int k=0;k<cln[c];k++){
            int p=cl[c][k];
            if(stamp[p]==stmp) continue;
            int ok=1;
            for(int j=0;j<PS;j++){ int cc=pl[p][j]; int x=cc%N,y=cc/N; if(x<x0||x>x1||y<y0||y>y1){ok=0;break;} }
            if(!ok) continue;
            stamp[p]=stmp; cand[ncand++]=p;
        }
    }
    for(int i=0;i<ncand;i++){ int p=cand[i]; cblocked[i]=0; }
    /* map placement -> candidate index */
    for(int i=0;i<ncand;i++) stamp[cand[i]]=stmp; /* keep */
    /* build cell->candidate lists: need index of candidate per placement: use index array */
    static int cidx[MAXP];
    for(int i=0;i<ncand;i++) cidx[cand[i]]=i;
    for(int i=0;i<ncand;i++){ int p=cand[i]; for(int j=0;j<PS;j++){ int c=pl[p][j]; if(wcln[c]<64) wcl[c][wcln[c]++]=i; } }
    for(int i=0;i<ncand;i++){ int p=cand[i]; for(int j=0;j<PS;j++) if(cover[pl[p][j]]) cblocked[i]++; }
    for(int step=0;step<400;step++){
        int bestc=-1,bestn=1000000;
        int sm=sample<nwin?sample:nwin;
        for(int t=0;t<sm;t++){
            int c=win[rnd()%nwin];
            if(cover[c]) continue;
            int cnt=0;
            for(int k=0;k<wcln[c];k++) if(cblocked[wcl[c][k]]==0) cnt++;
            if(cnt>0&&cnt<bestn){bestn=cnt;bestc=c;}
        }
        if(bestc<0){
            int found=0;
            for(int wi=0;wi<nwin&&!found;wi++){ int c=win[wi]; if(cover[c]) continue;
                int cnt=0; for(int k=0;k<wcln[c];k++) if(cblocked[wcl[c][k]]==0) cnt++;
                if(cnt>0){bestc=c;found=1;} }
            if(!found) break;
        }
        int pick=-1,nf=0;
        for(int k=0;k<wcln[bestc];k++){ int ci=wcl[bestc][k]; if(cblocked[ci]==0){ nf++; if(rnd()%nf==0) pick=ci; } }
        if(pick<0) break;
        int p=cand[pick];
        addp(p);
        for(int j=0;j<PS;j++){ int c=pl[p][j]; for(int k=0;k<wcln[c];k++) cblocked[wcl[c][k]]++; }
    }
}

static int bestcount=0;
static void save(const char*fn){
    FILE*f=fopen(fn,"w");
    for(int i=0;i<ncur;i++){ int p=curlist[i]; for(int j=0;j<PS;j++) fprintf(f,"%d %d%s",pl[p][j]%N,pl[p][j]/N,j==PS-1?"\n":" "); }
    fclose(f);
}
int main(int argc,char**argv){
    double tlim=argc>1?atof(argv[1]):30.0;
    unsigned seed=argc>2?(unsigned)atoi(argv[2]):1;
    const char*initf=argc>3?argv[3]:"sol283.txt";
    rs^=((unsigned long long)seed*2654435761ULL)|1;
    clock_t t0=clock();
    gens(); genpl();
    for(int i=0;i<np;i++) stamp[i]=-1;
    /* read init */
    FILE*f=fopen(initf,"r");
    if(!f){fprintf(stderr,"no init\n");return 1;}
    ncur=0;
    char line[512];
    while(fgets(line,sizeof line,f)){
        int v[14],k=0; char*p=line;
        while(*p && k<14){ while(*p==' '||*p=='\n'||*p=='\t')p++; if(!*p)break; v[k++]=strtol(p,&p,10); }
        if(k<14) continue;
        int mx=99,my=99,a[PS][2];
        for(int q=0;q<PS;q++){ int x=v[2*q],y=v[2*q+1]; if(x<mx)mx=x; if(y<my)my=y; }
        for(int q=0;q<PS;q++){ a[q][0]=v[2*q]-mx; a[q][1]=v[2*q+1]-my; }
        int sh=-1; for(int q=0;q<nshapes;q++) if(same(shapes[q],a)){sh=q;break;}
        if(sh<0){ fprintf(stderr,"bad piece\n"); return 1; }
        int pi=pidx[sh][mx][my];
        if(pi<0){ fprintf(stderr,"bad place\n"); return 1; }
        addp(pi);
    }
    fclose(f);
    bestcount=ncur;
    fprintf(stderr,"init=%d\n",ncur);
    save("lns_best.txt");
    long iters=0;
    int unc[NC];
    while(1){
        if((iters&63)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>tlim) break; }
        iters++;
        int nu=0;
        for(int c=0;c<NC;c++) if(!cover[c]) unc[nu++]=c;
        if(nu==0) break;
        int uc=unc[rnd()%nu];
        int ux=uc%N, uy=uc/N;
        int h=2+rnd()%3;
        int x0=ux-h, x1=ux+h, y0=uy-h, y1=uy+h;
        if(x0<0)x0=0; if(y0<0)y0=0; if(x1>=N)x1=N-1; if(y1>=N)y1=N-1;
        int rem[400],nrem=0;
        int bx0=x0,by0=y0,bx1=x1,by1=y1;
        for(int i=0;i<ncur;i++){
            int p=curlist[i], hit=0;
            for(int j=0;j<PS;j++){ int x=pl[p][j]%N,y=pl[p][j]/N; if(x>=x0&&x<=x1&&y>=y0&&y<=y1){hit=1;break;} }
            if(hit){ rem[nrem++]=p;
              for(int j=0;j<PS;j++){int x=pl[p][j]%N,y=pl[p][j]/N; if(x<bx0)bx0=x; if(x>bx1)bx1=x; if(y<by0)by0=y; if(y>by1)by1=y;} }
        }
        bx0--;by0--;bx1++;by1++;
        if(bx0<0)bx0=0; if(by0<0)by0=0; if(bx1>=N)bx1=N-1; if(by1>=N)by1=N-1;
        int before=ncur;
        for(int i=0;i<nrem;i++) remp(rem[i]);
        refill(bx0,by0,bx1,by1,150);
        if(ncur<before){
            for(int i=0;i<ncur;i++){ /* remove pieces not in rem */ }
            /* simple restore: remove all currently placed pieces that were newly added */
            int cnt2=ncur; int newp[400],nn=0;
            /* mark removed set */
            static int isrem[MAXP];
            for(int i=0;i<nrem;i++) isrem[rem[i]]=1;
            for(int i=0;i<cnt2;i++) if(!isrem[curlist[i]]) newp[nn++]=curlist[i];
            for(int i=0;i<nn;i++) remp(newp[i]);
            for(int i=0;i<nrem;i++){ addp(rem[i]); isrem[rem[i]]=0; }
        } else if(ncur>bestcount){ bestcount=ncur; save("lns_best.txt"); }
    }
    fprintf(stderr,"best=%d iters=%ld\n",bestcount,iters);
    return 0;
}
