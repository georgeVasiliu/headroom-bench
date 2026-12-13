#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

int W,H,NCELL,NR;
int *rowcells;      /* NR*7 cell indices */
int *cellrows;      /* for each cell: list of row ids */
int *cellrowstart;  /* NCELL+1 offsets */
int shapes[8][7][2], nshapes;
double deadline;
int *cov;           /* per cell: row id covering it, or -1 */
int *sol;           /* chosen rows */
int best=0, bestsol[4000];
int curdepth=0;
int currows[4000];
long long nodes=0;
int timeout_flag=0;

void buildshapes(void){
    int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int cur[7][2],tmp[7][2];
    for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
    int seen[8][7][2]; int ns=0;
    for(int r=0;r<4;r++){
        for(int refl=0;refl<2;refl++){
            int a[7][2];
            for(int i=0;i<7;i++){a[i][0]=cur[i][0];a[i][1]=cur[i][1];}
            if(refl) for(int i=0;i<7;i++) a[i][0]=-a[i][0];
            int mx=a[0][0],my=a[0][1];
            for(int i=1;i<7;i++){if(a[i][0]<mx)mx=a[i][0]; if(a[i][1]<my)my=a[i][1];}
            for(int i=0;i<7;i++){a[i][0]-=mx;a[i][1]-=my;}
            for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
                if(a[j][0]<a[i][0]||(a[j][0]==a[i][0]&&a[j][1]<a[i][1])){int t0=a[i][0],t1=a[i][1];a[i][0]=a[j][0];a[i][1]=a[j][1];a[j][0]=t0;a[j][1]=t1;}
            int dup=0;
            for(int s=0;s<ns;s++){int same=1;for(int i=0;i<7;i++) if(seen[s][i][0]!=a[i][0]||seen[s][i][1]!=a[i][1]) same=0; if(same){dup=1;break;}}
            if(!dup){for(int i=0;i<7;i++){seen[ns][i][0]=a[i][0];seen[ns][i][1]=a[i][1];}ns++;}
        }
        for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1];tmp[i][0]=y;tmp[i][1]=-x;}
        for(int i=0;i<7;i++){cur[i][0]=tmp[i][0];cur[i][1]=tmp[i][1];}
    }
    nshapes=ns;
    for(int s=0;s<ns;s++)for(int i=0;i<7;i++){shapes[s][i][0]=seen[s][i][0];shapes[s][i][1]=seen[s][i][1];}
}

void genplacements(void){
    int cap=W*H*8+10;
    rowcells=malloc(sizeof(int)*7*cap);
    NR=0;
    for(int s=0;s<nshapes;s++){
        int mw=0,mh=0;
        for(int i=0;i<7;i++){if(shapes[s][i][0]>mw)mw=shapes[s][i][0]; if(shapes[s][i][1]>mh)mh=shapes[s][i][1];}
        for(int dy=0;dy+mh<H;dy++)for(int dx=0;dx+mw<W;dx++){
            int *p=rowcells+7*NR;
            for(int i=0;i<7;i++) p[i]=(shapes[s][i][1]+dy)*W+shapes[s][i][0]+dx;
            NR++;
        }
    }
    NCELL=W*H;
    cellrowstart=malloc(sizeof(int)*(NCELL+1));
    int *cnt=calloc(NCELL,sizeof(int));
    for(int r=0;r<NR;r++)for(int k=0;k<7;k++)cnt[rowcells[7*r+k]]++;
    int tot=0;
    for(int c=0;c<NCELL;c++){cellrowstart[c]=tot;tot+=cnt[c];}
    cellrowstart[NCELL]=tot;
    cellrows=malloc(sizeof(int)*tot);
    int *pos=malloc(sizeof(int)*NCELL);
    memcpy(pos,cellrowstart,sizeof(int)*NCELL);
    for(int r=0;r<NR;r++)for(int k=0;k<7;k++)cellrows[pos[rowcells[7*r+k]]++]=r;
    free(pos);free(cnt);
}

int counts[3000];

/* choose uncovered cell with fewest available placements; return -1 if all covered */
int choose_cell(int *ncnt){
    int bestc=-1,bestn=1e9;
    for(int c=0;c<NCELL;c++){
        if(cov[c]!=-1) continue;
        int n=0;
        for(int t=cellrowstart[c];t<cellrowstart[c+1];t++){
            int r=cellrows[t];int ok=1;
            for(int k=0;k<7;k++) if(cov[rowcells[7*r+k]]!=-1){ok=0;break;}
            if(ok)n++;
        }
        if(n<bestn){bestn=n;bestc=c;if(n<=1)break;}
    }
    *ncnt=bestn;
    return bestc;
}

int uncovered_count(void){
    int n=0;for(int c=0;c<NCELL;c++) if(cov[c]==-1)n++;return n;
}

void dfs(void){
    if(++nodes%1000==0 && (double)clock()/CLOCKS_PER_SEC>deadline){timeout_flag=1;}
    if(timeout_flag) return;
    int ncnt;
    int c=choose_cell(&ncnt);
    if(c==-1){
        if(curdepth>best){best=curdepth;memcpy(bestsol,currows,sizeof(int)*curdepth);}
        return;
    }
    if(curdepth + (uncovered_count())/7 <= best) return;
    /* branch 1: place pieces covering c */
    for(int t=cellrowstart[c];t<cellrowstart[c+1];t++){
        int r=cellrows[t];int ok=1;
        for(int k=0;k<7;k++) if(cov[rowcells[7*r+k]]!=-1){ok=0;break;}
        if(!ok) continue;
        for(int k=0;k<7;k++) cov[rowcells[7*r+k]]=r;
        currows[curdepth++]=r;
        dfs();
        curdepth--;
        for(int k=0;k<7;k++) cov[rowcells[7*r+k]]=-1;
        if(timeout_flag) return;
    }
    /* branch 2: leave cell c uncovered */
    cov[c]=-2;
    dfs();
    cov[c]=-1;
}

int main(int argc,char**argv){
    W=atoi(argv[1]);H=atoi(argv[2]);
    deadline=atof(argv[3]);
    const char*outf=argv[4];
    buildshapes();genplacements();
    cov=malloc(sizeof(int)*NCELL);
    for(int i=0;i<NCELL;i++)cov[i]=-1;
    dfs();
    fprintf(stderr,"best=%d timeout=%d nodes=%lld\n",best,timeout_flag,nodes);
    FILE*f=fopen(outf,"w");
    for(int i=0;i<best;i++){
        int r=bestsol[i];
        for(int k=0;k<7;k++){int cell=rowcells[7*r+k];fprintf(f,"%d %d%s",cell%W,cell/W,k==6?"\n":" ");}
    }
    fclose(f);
    return 0;
}
