#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
int W=47,H=47,NCELL=47*47,NR;
int *rowcells;
int shapes[8][7][2], nshapes;
int *cellrows,*cellrowstart;
int owner[2209];
int plrows[400]; int npl=0;   /* current piece rows */
double deadline;
int winx0,winx1,winy0,winy1;
int curcnt,bestcnt;
int stk[400],bestrows[400];
int nodes; long long totnodes=0;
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
int inwin(int c){int x=c%W,y=c/W;return x>=winx0&&x<=winx1&&y>=winy0&&y<=winy1;}
int freecnt(void){int n=0;for(int y=winy0;y<=winy1;y++)for(int x=winx0;x<=winx1;x++) if(owner[y*W+x]==-1)n++;return n;}
void wdfs(void){
    if(++nodes>150000) return;
    int c=-1;
    for(int y=winy0;y<=winy1&&c<0;y++)for(int x=winx0;x<=winx1;x++){int cc=y*W+x; if(owner[cc]==-1){c=cc;break;}}
    if(c<0){ if(curcnt>bestcnt){bestcnt=curcnt;for(int i=0;i<curcnt;i++)bestrows[i]=stk[i];}
        return; }
    if(curcnt+freecnt()/7<=bestcnt) return;
    for(int t=cellrowstart[c];t<cellrowstart[c+1];t++){
        int r=cellrows[t];int ok=1;
        for(int k=0;k<7;k++){int cc=rowcells[7*r+k]; if(owner[cc]!=-1||!inwin(cc)){ok=0;break;}}
        if(!ok) continue;
        for(int k=0;k<7;k++) owner[rowcells[7*r+k]]=-3;
        stk[curcnt++]=r;
        wdfs();
        curcnt--;
        for(int k=0;k<7;k++) owner[rowcells[7*r+k]]=-1;
    }
    owner[c]=-4; /* waste */
    wdfs();
    owner[c]=-1;
}
int main(int argc,char**argv){
    deadline=atof(argv[1]);
    buildshapes();genplacements();
    /* read solution */
    FILE*f=fopen(argv[2],"r");
    for(int i=0;i<NCELL;i++) owner[i]=-1;
    int n=0; int v[14];
    while(1){
        int got=0;
        for(int i=0;i<14;i++){ if(fscanf(f,"%d",&v[i])!=1){got=1;break;} }
        if(got) break;
        int r=-1;
        for(int rr=0;rr<NR&&r<0;rr++){
            int ok=1;
            for(int i=0;i<7;i++){int cc=v[2*i+1]*W+v[2*i];int found=0;
                for(int k=0;k<7;k++) if(rowcells[7*rr+k]==cc){found=1;break;}
                if(!found){ok=0;break;}}
            if(ok){int same=1;for(int i=0;i<7;i++){int cc=v[2*i+1]*W+v[2*i];int found=0;for(int k=0;k<7;k++) if(rowcells[7*rr+k]==cc){found=1;break;} if(!found)same=0;} if(same) r=rr;}
        }
        if(r<0){fprintf(stderr,"bad piece\n");return 1;}
        for(int k=0;k<7;k++) owner[rowcells[7*r+k]]=n;
        plrows[n++]=r;
    }
    fclose(f);
    fprintf(stderr,"read %d pieces\n",n);
    int besttotal=n;
    srand(12345);
    long long it=0;
    while((double)clock()/CLOCKS_PER_SEC<deadline){
        it++;
        int w=12+rand()%11, h=12+rand()%11;
        winx0=rand()%(W-w+1); winy0=rand()%(H-h+1);
        winx1=winx0+w-1; winy1=winy0+h-1;
        /* remove pieces intersecting window */
        int removed[400],nrem=0;
        for(int i=0;i<n;i++){
            int r=plrows[i],hit=0;
            for(int k=0;k<7;k++) if(inwin(rowcells[7*r+k])){hit=1;break;}
            if(hit) removed[nrem++]=i;
        }
        if(nrem==0) continue;
        /* free those cells */
        int saved[400][7]; int savedrows[400];
        for(int a=0;a<nrem;a++){int i=removed[a];int r=plrows[i];savedrows[a]=r;
            for(int k=0;k<7;k++){int cc=rowcells[7*r+k];saved[a][k]=owner[cc];owner[cc]=-1;}}
        /* compact plrows: keep non-removed */
        int newpl[400],nn=0;
        for(int i=0;i<n;i++){int rem=0;for(int a=0;a<nrem;a++) if(removed[a]==i){rem=1;break;} if(!rem) newpl[nn++]=plrows[i];}
        for(int i=0;i<nn;i++) plrows[i]=newpl[i]; n=nn;
        curcnt=0; bestcnt=0; nodes=0;
        wdfs();
        totnodes+=nodes;
        if(bestcnt>nrem){
            /* apply: chosen has bestcnt entries all -3; need actual rows */
            /* re-run to capture rows: we stored only markers. Reconstruct by scanning owner==-3 */
            for(int a=0;a<bestcnt;a++){int r=bestrows[a];for(int k=0;k<7;k++) owner[rowcells[7*r+k]]=n; plrows[n++]=r;}
            besttotal += bestcnt-nrem;
            fprintf(stderr,"it %lld window %dx%d removed %d new %d total %d t=%.1f\n",it,w,h,nrem,bestcnt,besttotal,(double)clock()/CLOCKS_PER_SEC);
            FILE*o=fopen(argv[3],"w");
            for(int i=0;i<n;i++){int r=plrows[i];
                for(int k=0;k<7;k++){int cc=rowcells[7*r+k];fprintf(o,"%d %d%s",cc%W,cc/W,k==6?"\n":" ");}}
            fclose(o);
        } else {
            /* revert: restore owner from saved */
            for(int a=0;a<nrem;a++){int r=savedrows[a];for(int k=0;k<7;k++){int cc=rowcells[7*r+k];owner[cc]=saved[a][k];} }
            /* restore plrows: append removed back (order doesn't matter) */
            for(int a=0;a<nrem;a++) plrows[n++]=savedrows[a];
            for(int c=0;c<NCELL;c++) if(owner[c]<-1) owner[c]=-1;
        }
    }
    fprintf(stderr,"done total=%d iters=%lld\n",besttotal,it);
    return 0;
}
