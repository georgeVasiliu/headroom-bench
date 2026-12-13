#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/time.h>
static int W=47,H=47,NC;
#define MAXP 20000
static int pl[MAXP][7]; static int np;
static int *cellpl[2209]; static int cellpln[2209]; static int cellcap[2209];
static int occ[2209], free_[2209], avail[2209];
static int stamp_[MAXP]; static int curstamp=1;
static int placed[MAXP], nplaced;
static int bestn; static int bestsol[MAXP];
static struct timeval t0; static double elapsed(){struct timeval t;gettimeofday(&t,0);return (t.tv_sec-t0.tv_sec)+(t.tv_usec-t0.tv_usec)*1e-6;}
static int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int shapes[8][7][2]; static int nshapes;
static void normshape(int c[7][2],int o[7][2]){int mx=999,my=999;for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}for(int i=0;i<7;i++){o[i][0]=c[i][0]-mx;o[i][1]=c[i][1]-my;}for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(o[j][0]<o[i][0]||(o[j][0]==o[i][0]&&o[j][1]<o[i][1])){int a=o[i][0],b=o[i][1];o[i][0]=o[j][0];o[i][1]=o[j][1];o[j][0]=a;o[j][1]=b;}}
static void addshape(int s[7][2]){int n[7][2];normshape(s,n);for(int k=0;k<nshapes;k++){int same=1;for(int i=0;i<7;i++)if(shapes[k][i][0]!=n[i][0]||shapes[k][i][1]!=n[i][1]){same=0;break;}if(same)return;}for(int i=0;i<7;i++){shapes[nshapes][i][0]=n[i][0];shapes[nshapes][i][1]=n[i][1];}nshapes++;}
static void genshapes(){int cur[7][2];for(int i=0;i<7;i++){cur[i][0]=P[i][0];cur[i][1]=P[i][1];}for(int r=0;r<4;r++){int nx[7][2];for(int i=0;i<7;i++){nx[i][0]=cur[i][1];nx[i][1]=-cur[i][0];}for(int i=0;i<7;i++){cur[i][0]=nx[i][0];cur[i][1]=nx[i][1];}addshape(cur);int m[7][2];for(int i=0;i<7;i++){m[i][0]=-cur[i][0];m[i][1]=cur[i][1];}addshape(m);}}

static void compute_avail(){
    for(int c=0;c<NC;c++)avail[c]=0;
    for(int q=0;q<np;q++){int ok=1;for(int j=0;j<7;j++)if(occ[pl[q][j]]){ok=0;break;}if(ok)for(int j=0;j<7;j++)avail[pl[q][j]]++;}
}
static void do_place(int p){
    for(int i=0;i<7;i++)occ[pl[p][i]]=1;
    curstamp++;
    for(int i=0;i<7;i++){int c=pl[p][i];for(int k=0;k<cellpln[c];k++){int q=cellpl[c][k];if(stamp_[q]==curstamp)continue;stamp_[q]=curstamp;for(int j=0;j<7;j++){int d=pl[q][j];if(!occ[d])avail[d]--;}}}
    placed[nplaced++]=p;
}
static void do_remove(int idx){ /* remove placed[idx] */
    int p=placed[idx];
    for(int i=0;i<7;i++)occ[pl[p][i]]=0;
    placed[idx]=placed[--nplaced];
}
static int greedy_fill(int rnd){
    /* assumes avail[] current; fills until no free cell has avail>0 */
    int added=0;
    for(;;){
        int best=-1,bv=1<<30;
        for(int c=0;c<NC;c++) if(!occ[c]&&avail[c]>0&&avail[c]<bv){bv=avail[c];best=c;}
        if(best<0)break;
        int cand[600],nc2=0;
        for(int k=0;k<cellpln[best];k++){int q=cellpl[best][k];int ok=1;for(int j=0;j<7;j++)if(occ[pl[q][j]]){ok=0;break;}if(ok)cand[nc2++]=q;}
        if(nc2==0){avail[best]=0;continue;}
        int p=cand[rand()%nc2];
        do_place(p); added++;
    }
    return added;
}
int main(int argc,char**argv){
    double timelimit=20; unsigned seed=1; const char*outf="best.txt"; const char*seedf="seed.txt";
    for(int i=1;i<argc;i++){if(!strcmp(argv[i],"-t"))timelimit=atof(argv[++i]);else if(!strcmp(argv[i],"-seed"))seed=atoi(argv[++i]);else if(!strcmp(argv[i],"-o"))outf=argv[++i];else if(!strcmp(argv[i],"-s"))seedf=argv[++i];}
    gettimeofday(&t0,0); srand(seed);
    NC=W*H; genshapes(); np=0;
    for(int s=0;s<nshapes;s++)for(int dx=-4;dx<W+4;dx++)for(int dy=-4;dy<H+4;dy++){int ok=1;for(int i=0;i<7;i++){int x=shapes[s][i][0]+dx,y=shapes[s][i][1]+dy;if(x<0||x>=W||y<0||y>=H){ok=0;break;}pl[np][i]=y*W+x;}if(ok)np++;}
    for(int c=0;c<NC;c++){cellpln[c]=0;cellcap[c]=64;cellpl[c]=malloc(sizeof(int)*64);}
    for(int q=0;q<np;q++)for(int i=0;i<7;i++){int c=pl[q][i];if(cellpln[c]>=cellcap[c]){cellcap[c]*=2;cellpl[c]=realloc(cellpl[c],sizeof(int)*cellcap[c]);}cellpl[c][cellpln[c]++]=q;}
    /* load seed */
    FILE*f=fopen(seedf,"r");
    char line[512];
    while(fgets(line,sizeof(line),f)){
        int v[14]; int n=0; char*tok=strtok(line," \n");while(tok&&n<14){v[n++]=atoi(tok);tok=strtok(NULL," \n");}
        if(n<14)continue;
        int cells[7];for(int i=0;i<7;i++)cells[i]=v[2*i+1]*W+v[2*i];
        /* find placement id matching cell set */
        int p=-1;
        int c0=cells[0];
        for(int k=0;k<cellpln[c0]&&p<0;k++){int q=cellpl[c0][k];int cnt=0;for(int j=0;j<7;j++)for(int i2=0;i2<7;i2++)if(pl[q][j]==cells[i2])cnt++;if(cnt==7)p=q;}
        if(p<0){fprintf(stderr,"seed piece not found\n");return 1;}
        for(int i=0;i<7;i++)occ[pl[p][i]]=1;
        placed[nplaced++]=p;
    }
    fclose(f);
    fprintf(stderr,"seed pieces %d\n",nplaced);
    bestn=nplaced; memcpy(bestsol,placed,sizeof(int)*nplaced);
    long long iters=0;
    while(elapsed()<timelimit){
        iters++;
        /* pick target: random uncovered cell 70%, else random cell */
        int tx,ty;
        if(rand()%10<7){
            int tries=0,found=-1;
            while(tries<200){int c=rand()%NC;if(!occ[c]){found=c;break;}tries++;}
            if(found<0){tx=rand()%W;ty=rand()%H;}else{tx=found%W;ty=found/W;}
        }else{tx=rand()%W;ty=rand()%H;}
        int r=5+rand()%5;
        int x0=tx-r,x1=tx+r,y0=ty-r,y1=ty+r;
        if(x0<0)x0=0;if(y0<0)y0=0;if(x1>=W)x1=W-1;if(y1>=H)y1=H-1;
        /* remove pieces intersecting box */
        int rem=0;
        for(int i=nplaced-1;i>=0;i--){
            int p=placed[i];int inter=0;
            for(int j=0;j<7;j++){int x=pl[p][j]%W,y=pl[p][j]/W;if(x>=x0&&x<=x1&&y>=y0&&y<=y1){inter=1;break;}}
            if(inter){do_remove(i);rem++;}
        }
        compute_avail();
        greedy_fill(1);
        if(nplaced>=bestn){
            if(nplaced>bestn){bestn=nplaced;memcpy(bestsol,placed,sizeof(int)*nplaced);
                FILE*g=fopen(outf,"w");
                for(int i=0;i<nplaced;i++){int p=placed[i];for(int j=0;j<7;j++)fprintf(g,"%d %d ",pl[p][j]%W,pl[p][j]/W);fprintf(g,"\n");}
                fclose(g);
                fprintf(stderr,"iter %lld best=%d t=%.1f\n",iters,bestn,elapsed());
            }
        } else {
            /* revert: restore best */
            nplaced=0;
            for(int c=0;c<NC;c++)occ[c]=0;
            for(int i=0;i<bestn;i++){int p=bestsol[i];for(int j=0;j<7;j++)occ[pl[p][j]]=1;placed[nplaced++]=p;}
        }
    }
    printf("BEST %d iters=%lld\n",bestn,iters);
    return 0;
}
