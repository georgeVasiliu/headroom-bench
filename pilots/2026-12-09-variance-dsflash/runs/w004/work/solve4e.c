#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

int W,H,NCELL,NR;
int *rowcells;
int shapes[8][7][2], nshapes;
double deadline; int timeout_flag=0;
int L[300000],R[300000],U[300000],D[300000],C[300000],S[300000],rowid[300000];
int nnode;
int nactive;
int currows[4000],curdepth=0;
int waste,maxwaste;
int best=0,bestsol[4000];
long long nodes=0;
int node_limit=2000000000;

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
}

void init_dlx(void){
    nnode=NCELL+1;
    for(int i=0;i<=NCELL;i++){L[i]=i-1;R[i]=i+1;U[i]=i;D[i]=i;C[i]=i;S[i]=0;rowid[i]=-1;}
    L[0]=NCELL;R[NCELL]=0;
    for(int r=0;r<NR;r++){
        int first=-1,prev=-1;
        for(int k=0;k<7;k++){
            int col=rowcells[7*r+k]+1;
            int node=nnode++;
            C[node]=col;rowid[node]=r;
            D[U[col]]=node;U[node]=U[col];D[node]=col;U[col]=node;
            S[col]++;
            if(first<0){first=node;prev=node;L[node]=node;R[node]=node;}
            else {R[prev]=node;L[node]=prev;R[node]=first;L[first]=node;prev=node;}
        }
    }
    nactive=NCELL;
    if(getenv("DBG")){for(int i=1;i<=6;i++)fprintf(stderr,"Sinit[%d]=%d ",i,S[i]);fprintf(stderr,"\n");}
}

void cover(int c){
    R[L[c]]=R[c];L[R[c]]=L[c]; nactive--;
    for(int i=D[c];i!=c;i=D[i]) for(int j=R[i];j!=i;j=R[j]){U[D[j]]=U[j];D[U[j]]=D[j];S[C[j]]--;}
}
void uncover(int c){
    for(int i=U[c];i!=c;i=U[i]) for(int j=L[i];j!=i;j=L[j]){U[D[j]]=j;D[U[j]]=j;S[C[j]]++;}
    R[L[c]]=c;L[R[c]]=c; nactive++;
}

void record(void){
    if(curdepth>best){best=curdepth;memcpy(bestsol,currows,sizeof(int)*curdepth);
        fprintf(stderr,"new best %d waste %d nodes %lld t=%.1f\n",best,waste,nodes,(double)clock()/CLOCKS_PER_SEC);}
}

void dfs(void){
    if(++nodes%4096==0){
        if((double)clock()/CLOCKS_PER_SEC>deadline){timeout_flag=1;}
    }
    if(timeout_flag) return;
    if(curdepth+(nactive)/7<=best){ if(curdepth>best){record();} return; }
    if(R[0]==0){ record(); return; }
    int bestc=-1,bests=1e9;
    for(int c=R[0];c!=0;c=R[c]){ if(S[c]<bests){bests=S[c];bestc=c; if(bests<=1)break;} }
    int c=bestc;
    if(bests==0){
        if(waste<maxwaste){ waste++; cover(c); dfs(); uncover(c); waste--; }
        return;
    }
    /* try rows */
    cover(c);
    if(getenv("DBG")&&curdepth<2){for(int i=1;i<=6;i++)fprintf(stderr,"afterCover[%d]=%d ",i,S[i]);fprintf(stderr,"\n");}
    for(int rn=D[c];rn!=c;rn=D[rn]){
        currows[curdepth++]=rowid[rn];
        for(int j=R[rn];j!=rn;j=R[j]) cover(C[j]);
        dfs();
        for(int j=L[rn];j!=rn;j=L[j]) uncover(C[j]);
        curdepth--;
        if(timeout_flag) break;
    }
    uncover(c);
    if(timeout_flag) return;
    if(waste<maxwaste){ waste++; cover(c); dfs(); uncover(c); waste--; }
}

int main(int argc,char**argv){
    W=atoi(argv[1]);H=atoi(argv[2]);
    deadline=atof(argv[3]); maxwaste=atoi(argv[4]);
    const char*outf=argv[5];
    buildshapes();genplacements();init_dlx();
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
