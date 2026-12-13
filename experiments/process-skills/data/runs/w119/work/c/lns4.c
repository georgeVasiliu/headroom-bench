#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define NC (N*N)
static int PX[7]={0,0,0,0,1,2,2};
static int PY[7]={0,1,2,3,1,0,1};
int nrm[8][7][2]; int nshapes=0;
void normsh(int s[7][2], int out[7][2]){
    int mx=100,my=100;
    for(int i=0;i<7;i++){if(s[i][0]<mx)mx=s[i][0]; if(s[i][1]<my)my=s[i][1];}
    for(int i=0;i<7;i++){out[i][0]=s[i][0]-mx; out[i][1]=s[i][1]-my;}
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
        if(out[j][0]<out[i][0]||(out[j][0]==out[i][0]&&out[j][1]<out[i][1])){
            int a=out[i][0],b=out[i][1]; out[i][0]=out[j][0];out[i][1]=out[j][1];out[j][0]=a;out[j][1]=b;}
    }
}
int eq(int a[7][2],int b[7][2]){for(int i=0;i<7;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
void genshapes(){
    int cur[7][2], tmp[7][2], t2[7][2], out[7][2];
    for(int i=0;i<7;i++){cur[i][0]=PX[i];cur[i][1]=PY[i];}
    for(int r=0;r<4;r++){
        for(int i=0;i<7;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}
        memcpy(cur,tmp,sizeof(tmp));
        normsh(cur,out); int f=0;
        for(int k=0;k<nshapes;k++)if(eq(nrm[k],out)){f=1;break;}
        if(!f){memcpy(nrm[nshapes],out,sizeof(out));nshapes++;}
        for(int i=0;i<7;i++){t2[i][0]=-cur[i][0];t2[i][1]=cur[i][1];}
        normsh(t2,out); f=0;
        for(int k=0;k<nshapes;k++)if(eq(nrm[k],out)){f=1;break;}
        if(!f){memcpy(nrm[nshapes],out,sizeof(out));nshapes++;}
    }
}
typedef struct { int cells[7]; } Pl;
Pl pl[40000]; int npl=0;
int bycell[NC][10]; int bc_n[NC];
unsigned char used[NC];
int sol[400]; int nsol=0;
unsigned int rngstate=88172645u;
static inline unsigned int rnd(){ rngstate^=rngstate<<13; rngstate^=rngstate>>17; rngstate^=rngstate<<5; return rngstate;}
static inline double frnd(){ return (rnd()&0xffffff)/16777216.0; }
int rx0,ry0,rx1,ry1,F,target;
long long nodes,nodeLimit;
int stack_[400]; int nstack=0;
int holearr[2600]; int nhole=0;
int dfs(int startIdx,int holesUsed,int placed){
    if((F-holesUsed)/7 < target) return 0;
    if(placed==target) return 1;
    if(++nodes>nodeLimit) return -1;
    int i=startIdx;
    while(i<NC){ if(!used[i]){int x=i%N,y=i/N; if(x>=rx0&&x<=rx1&&y>=ry0&&y<=ry1) break;} i++; }
    if(i>=NC) return 0;
    int *lst=bycell[i]; int n=bc_n[i];
    for(int t=0;t<n;t++){
        Pl*q=&pl[lst[t]];
        int ok=1;
        for(int k=0;k<7;k++){int c=q->cells[k]; if(used[c]){ok=0;break;} int x=c%N,y=c/N; if(x<rx0||x>rx1||y<ry0||y>ry1){ok=0;break;}}
        if(!ok) continue;
        for(int k=0;k<7;k++) used[q->cells[k]]=1;
        stack_[nstack++]=lst[t];
        int r=dfs(i+1,holesUsed,placed+1);
        if(r==1) return 1;
        nstack--;
        for(int k=0;k<7;k++) used[q->cells[k]]=0;
        if(r<0) return -1;
    }
    if(holesUsed < F-7*target){
        used[i]=255; holearr[nhole++]=i;
        int r=dfs(i+1,holesUsed+1,placed);
        if(r==1) return 1;
        nhole--; used[i]=0;
        if(r<0) return -1;
    }
    return 0;
}
void savesol(const char*fn){
    FILE*f=fopen(fn,"w");
    for(int d=0;d<nsol;d++){Pl*q=&pl[sol[d]]; for(int k=0;k<7;k++)fprintf(f,"%d %d ",q->cells[k]%N,q->cells[k]/N); fprintf(f,"\n");}
    fclose(f);
}
int pc[14][7][2];
int find_place(int cells[7]){
    int first=NC; for(int k=0;k<7;k++) if(cells[k]<first) first=cells[k];
    for(int t=0;t<bc_n[first];t++){
        Pl*q=&pl[bycell[first][t]]; int ok=1;
        unsigned char m1[NC];
        for(int k=0;k<7;k++){int found=0;for(int j=0;j<7;j++) if(q->cells[j]==cells[k]){found=1;break;} if(!found){ok=0;break;}}
        if(ok) return bycell[first][t];
    }
    return -1;
}
int loadsol(const char*fn){
    FILE*f=fopen(fn,"r"); if(!f) return -1;
    int x,y; int cells[7]; int k=0; nsol=0;
    while(fscanf(f,"%d %d",&x,&y)==2){
        cells[k++]=y*N+x;
        if(k==7){
            int p=find_place(cells); if(p<0){fclose(f);return -2;}
            sol[nsol++]=p; k=0;
        }
    }
    fclose(f); return nsol;
}
void build_initial(int sx,int sy){
    memset(used,0,sizeof(used));
    for(int i=0;i<14;i++)for(int ax=-10;ax<=10;ax++)for(int ay=-10;ay<=10;ay++){
        int ox=7*ax+sx, oy=14*ay+sy;
        int cells[7]; int ok=1;
        for(int k=0;k<7;k++){
            int x=pc[i][k][0]+ox, y=pc[i][k][1]+oy;
            if(x<0||x>=N||y<0||y>=N){ok=0;break;}
            cells[k]=y*N+x;
        }
        if(!ok) continue;
        int ov=0; for(int k=0;k<7;k++) if(used[cells[k]]) ov=1;
        if(ov) continue;
        for(int k=0;k<7;k++) used[cells[k]]=1;
    }
    nsol=0;
    unsigned char vis[NC]; memcpy(vis,used,sizeof(used));
    for(int i=0;i<NC;i++){
        if(!vis[i]) continue;
        int found=-1;
        for(int t=0;t<bc_n[i];t++){
            Pl*q=&pl[bycell[i][t]];
            int ok=1; for(int k=0;k<7;k++) if(!vis[q->cells[k]]){ok=0;break;}
            if(ok){found=bycell[i][t];break;}
        }
        if(found<0){nsol=-1;return;}
        Pl*q=&pl[found];
        for(int k=0;k<7;k++) vis[q->cells[k]]=0;
        sol[nsol++]=found;
    }
}
int main(int argc,char**argv){
    double tlimit = argc>1?atof(argv[1]):20.0;
    long long nodelim = argc>2?atoll(argv[2]):50000;
    unsigned int seed = argc>3?(unsigned)atoll(argv[3]):12345u;
    const char* infile = argc>4?argv[4]:"";
    const char* outfile = argc>5?argv[5]:"/work/best.txt";
    int sizemode = argc>6?atoi(argv[6]):0;
    genshapes();
    for(int s=0;s<nshapes;s++){
        int w=0,h=0; for(int k=0;k<7;k++){if(nrm[s][k][0]>w)w=nrm[s][k][0]; if(nrm[s][k][1]>h)h=nrm[s][k][1];}
        w++;h++;
        for(int oy=0;oy+h<=N;oy++)for(int ox=0;ox+w<=N;ox++){
            Pl *q=&pl[npl];
            for(int k=0;k<7;k++) q->cells[k]=(nrm[s][k][1]+oy)*N+(nrm[s][k][0]+ox);
            npl++;
        }
    }
    for(int i=0;i<NC;i++) bc_n[i]=0;
    for(int p=0;p<npl;p++){
        int first=NC; for(int k=0;k<7;k++) if(pl[p].cells[k]<first) first=pl[p].cells[k];
        bycell[first][bc_n[first]++]=p;
    }
    FILE*pf=fopen("/work/pattern.txt","r");
    for(int i=0;i<14;i++)for(int k=0;k<7;k++){ if(fscanf(pf,"%d %d",&pc[i][k][0],&pc[i][k][1])!=2){printf("read err\n");return 1;} }
    fclose(pf);
    rngstate=seed*2654435761u+7;
    /* try all shifts, keep best */
    int bestinit=-1, bsx=0,bsy=0;
    int tmpsol[400]; int ntmpsol=0;
    for(int sx=0;sx<7;sx++)for(int sy=0;sy<14;sy++){
        build_initial(sx,sy);
        if(nsol>bestinit){bestinit=nsol;bsx=sx;bsy=sy;ntmpsol=nsol;memcpy(tmpsol,sol,sizeof(int)*nsol);}
    }
    printf("best initial=%d at shift %d %d\n",bestinit,bsx,bsy); fflush(stdout);
    build_initial(bsx,bsy);
    memcpy(sol,tmpsol,sizeof(int)*ntmpsol); nsol=ntmpsol;
    if(infile[0]){
        int n=loadsol(infile);
        if(n>0){ nsol=n; printf("loaded %d from %s\n",n,infile); fflush(stdout); }
    }
    /* recompute used from sol */
    memset(used,0,sizeof(used));
    for(int d=0;d<nsol;d++){Pl*q=&pl[sol[d]];for(int k=0;k<7;k++)used[q->cells[k]]=1;}
    int best=nsol;
    savesol(outfile);
    double t0=clock();
    long long iters=0, succ=0;
    int freecells[NC];
    while(1){
        iters++;
        if((iters&255)==0){
            if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) break;
        }
        /* free list */
        int nf=0; for(int i=0;i<NC;i++) if(!used[i]) freecells[nf++]=i;
        if(nf==0) break;
        int c=freecells[rnd()%nf];
        int cx=c%N, cy=c/N;
        int s;
        double r=frnd();
        int wx,wy,wx1,wy1;
        if(r<0.40){
            if(sizemode==0){ if(frnd()<0.5) s=8+rnd()%8; else if(frnd()<0.7) s=16+rnd()%10; else s=26+rnd()%16; }
            else if(sizemode==1){ if(frnd()<0.3) s=12+rnd()%8; else if(frnd()<0.7) s=20+rnd()%10; else s=30+rnd()%17; }
            else { if(frnd()<0.2) s=16+rnd()%10; else s=26+rnd()%21; }
            int hw=s/2;
            wx=cx-hw; wy=cy-hw; wx1=wx+s; wy1=wy+s;
        } else if(r<0.70){
            int wd=3+rnd()%6;
            wx=cx-wd/2; wx1=wx+wd; wy=0; wy1=N-1;
            if(frnd()<0.35){ wy=cy-2; wy1=cy+2+rnd()%(N-cy-3>0?N-cy-3:1); }
        } else {
            int ht=3+rnd()%6;
            wy=cy-ht/2; wy1=wy+ht; wx=0; wx1=N-1;
            if(frnd()<0.35){ wx=cx-2; wx1=cx+2+rnd()%(N-cx-3>0?N-cx-3:1); }
        }
        rx0=wx-3; ry0=wy-3; rx1=wx1+3; ry1=wy1+3;
        if(rx0<0)rx0=0; if(ry0<0)ry0=0; if(rx1>N-1)rx1=N-1; if(ry1>N-1)ry1=N-1;
        if(wx<0)wx=0; if(wy<0)wy=0; if(wx1>N-1)wx1=N-1; if(wy1>N-1)wy1=N-1;
        if(wx1<=wx||wy1<=wy) continue;
        int rem[400]; int nrem=0;
        for(int d=0;d<nsol;d++){
            Pl*q=&pl[sol[d]]; int hit=0;
            for(int k=0;k<7;k++){int x=q->cells[k]%N,y=q->cells[k]/N; if(x>=wx&&x<=wx1&&y>=wy&&y<=wy1){hit=1;break;}}
            if(hit) rem[nrem++]=d;
        }
        if(nrem==0) continue;
        for(int j=0;j<nrem;j++){Pl*q=&pl[sol[rem[j]]]; for(int k=0;k<7;k++) used[q->cells[k]]=0;}
        F=0; for(int y=ry0;y<=ry1;y++)for(int x=rx0;x<=rx1;x++) if(!used[y*N+x]) F++;
        int plateau = (frnd()<0.1);
        target = nrem + (plateau?0:1);
        int success=0;
        if(target>0 && F>=7*target){
            nodes=0; nodeLimit=nodelim; nstack=0; nhole=0;
            int rr=dfs(ry0*N+rx0,0,0);
            if(rr==1) success=1;
        }
        if(success){
            succ++;
            for(int k=0;k<nhole;k++) used[holearr[k]]=0;
            for(int k=0;k<nstack;k++){Pl*q=&pl[stack_[k]]; for(int kk=0;kk<7;kk++) used[q->cells[kk]]=1;}
            for(int j=nrem-1;j>=0;j--){ memmove(&sol[rem[j]],&sol[rem[j]+1],sizeof(int)*(nsol-rem[j]-1)); nsol--; }
            for(int k=0;k<nstack;k++) sol[nsol++]=stack_[k];
            if(nsol>best){best=nsol; printf("iter %lld pieces=%d (rem %d -> %d) t=%.2f\n",iters,nsol,nrem,target,(double)(clock()-t0)/CLOCKS_PER_SEC); fflush(stdout); savesol(outfile);}
        } else {
            for(int j=0;j<nrem;j++){Pl*q=&pl[sol[rem[j]]]; for(int k=0;k<7;k++) used[q->cells[k]]=1;}
        }
    }
    printf("final best=%d iters=%lld succ=%lld\n",best,iters,succ);
    savesol(outfile);
    return 0;
}
