#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXPL 20000

static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline int rnd(int m){return (int)(xr()%(unsigned long long)m);}

static int pcell[MAXPL][7];
static int np=0;
static int cellstart[NC+1];
static int *celllist;
static signed char blockcount[MAXPL];
static short counts[NC];
static char isfree[NC];
static int grid[NC];

static int piecepid[400];
static int piececell[400][7];
static int npieces=0;

static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};

static int shapes[8][7][2]; static int nshapes=0;

static void normshape(int s[7][2]){
    int mx=s[0][0],my=s[0][1];
    for(int i=1;i<7;i++){if(s[i][0]<mx)mx=s[i][0];if(s[i][1]<my)my=s[i][1];}
    for(int i=0;i<7;i++){s[i][0]-=mx;s[i][1]-=my;}
}
static void sortshape(int s[7][2]){
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
        if(s[j][0]<s[i][0]||(s[j][0]==s[i][0]&&s[j][1]<s[i][1])){int a=s[i][0],b=s[i][1];s[i][0]=s[j][0];s[i][1]=s[j][1];s[j][0]=a;s[j][1]=b;}
    }
}
static int eqshape(int a[7][2],int b[7][2]){for(int i=0;i<7;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
static void addshape(int s[7][2]){
    int t[7][2]; memcpy(t,s,sizeof(t)); normshape(t); sortshape(t);
    for(int i=0;i<nshapes;i++){int u[7][2];memcpy(u,shapes[i],sizeof(u));sortshape(u);if(eqshape(t,u))return;}
    memcpy(shapes[nshapes],t,sizeof(t)); nshapes++;
}
static void buildshapes(){
    int cur[7][2]; memcpy(cur,base,sizeof(cur));
    for(int r=0;r<4;r++){
        for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1];cur[i][0]=y;cur[i][1]=-x;}
        addshape(cur);
        int m[7][2]; for(int i=0;i<7;i++){m[i][0]=-cur[i][0];m[i][1]=cur[i][1];}
        addshape(m);
    }
}
static void buildplacements(){
    np=0;
    for(int si=0;si<nshapes;si++){
        int w=0,h=0;
        for(int i=0;i<7;i++){if(shapes[si][i][0]>w)w=shapes[si][i][0];if(shapes[si][i][1]>h)h=shapes[si][i][1];}
        for(int dx=0;dx+w<N;dx++)for(int dy=0;dy+h<N;dy++){
            for(int i=0;i<7;i++) pcell[np][i]=(shapes[si][i][0]+dx)+(shapes[si][i][1]+dy)*N;
            np++;
        }
    }
    // CSR
    for(int c=0;c<=NC;c++) cellstart[c]=0;
    for(int p=0;p<np;p++)for(int i=0;i<7;i++) cellstart[pcell[p][i]+1]++;
    for(int c=0;c<NC;c++) cellstart[c+1]+=cellstart[c];
    celllist=malloc(sizeof(int)*cellstart[NC]);
    int *fill=malloc(sizeof(int)*NC);
    memcpy(fill,cellstart,sizeof(int)*NC);
    for(int p=0;p<np;p++)for(int i=0;i<7;i++) celllist[fill[pcell[p][i]]++]=p;
    free(fill);
}

static void st_reset(){
    for(int c=0;c<NC;c++){isfree[c]=1;grid[c]=-1;counts[c]=(short)(cellstart[c+1]-cellstart[c]);}
    memset(blockcount,0,np);
    npieces=0;
}
static void doplace(int p){
    for(int i=0;i<7;i++){int d=pcell[p][i];isfree[d]=0;grid[d]=npieces;}
    for(int i=0;i<7;i++){
        int d=pcell[p][i];
        for(int k=cellstart[d];k<cellstart[d+1];k++){
            int q=celllist[k];
            if(blockcount[q]==0){ for(int j=0;j<7;j++) counts[pcell[q][j]]--; }
            blockcount[q]++;
        }
    }
    piecepid[npieces]=p;
    for(int i=0;i<7;i++) piececell[npieces][i]=pcell[p][i];
    npieces++;
}
static void dounplace(int slot){
    int p=piecepid[slot];
    for(int i=0;i<7;i++){int d=pcell[p][i];isfree[d]=1;grid[d]=-1;}
    // swap-remove
    int last=npieces-1;
    if(slot!=last){
        piecepid[slot]=piecepid[last];
        for(int i=0;i<7;i++){piececell[slot][i]=piececell[last][i];grid[piececell[slot][i]]=slot;}
    }
    npieces--;
    for(int i=0;i<7;i++){
        int d=pcell[p][i];
        for(int k=cellstart[d];k<cellstart[d+1];k++){
            int q=celllist[k];
            blockcount[q]--;
            if(blockcount[q]==0){ for(int j=0;j<7;j++) counts[pcell[q][j]]++; }
        }
    }
}
// greedy fill: MRV with random tie-breaking
static void greedyfill(){
    while(1){
        int bestc=-1,bestv=1000000,cnt=0;
        for(int c=0;c<NC;c++){
            if(isfree[c]){
                int v=counts[c];
                if(v>0){
                    if(v<bestv){bestv=v;bestc=c;cnt=1;}
                    else if(v==bestv){cnt++; if(rnd(cnt)==0) bestc=c;}
                }
            }
        }
        if(bestc<0) return;
        // choose random valid placement covering bestc
        int chosen=-1,nv=0;
        for(int k=cellstart[bestc];k<cellstart[bestc+1];k++){
            int q=celllist[k];
            if(blockcount[q]==0){ nv++; if(rnd(nv)==0) chosen=q; }
        }
        if(chosen<0) return; // shouldn't happen
        doplace(chosen);
    }
}
static int nholes(){
    int h=0; for(int c=0;c<NC;c++) if(isfree[c]) h++;
    return h;
}
static int bestn=0; static int bestpieces[400][7];
static void savebest(const char*path){
    FILE*f=fopen(path,"w");
    for(int k=0;k<bestn;k++){
        for(int i=0;i<7;i++) fprintf(f,"%d %d ",bestpieces[k][i]%N,bestpieces[k][i]/N);
        fprintf(f,"\n");
    }
    fclose(f);
}
static void record(){
    if(npieces>bestn){
        bestn=npieces;
        for(int k=0;k<npieces;k++) memcpy(bestpieces[k],piececell[k],sizeof(int)*7);
        savebest("/work/solution.txt");
        printf("best %d holes %d\n",bestn,NC-7*bestn); fflush(stdout);
    }
}
static int loadfile(const char*path){
    FILE*f=fopen(path,"r"); if(!f) return 0;
    char line[4096]; int cnt=0;
    while(fgets(line,sizeof(line),f)){
        int v[14],k=0; char*p=line;
        while(k<14){ while(*p==' '||*p=='\t')p++; if(*p=='\n'||*p=='\0')break; v[k++]=atoi(p); while(*p>='0'&&*p<='9')p++; }
        if(k<14) continue;
        int cells[7];
        for(int j=0;j<7;j++) cells[j]=v[2*j]+v[2*j+1]*N;
        int found=-1;
        for(int q=0;q<np&&found<0;q++){ int ok=1; for(int j=0;j<7;j++){int have=0;for(int t=0;t<7;t++) if(pcell[q][t]==cells[j]){have=1;break;} if(!have){ok=0;break;}} if(ok)found=q; }
        if(found>=0){ doplace(found); cnt++; }
    }
    fclose(f); return cnt;
}
int main(int argc,char**argv){
    double tlim = argc>1?atof(argv[1]):60.0;
    if(argc>2) rngstate=(unsigned long long)atoll(argv[2])*2654435761ULL+12345;
    buildshapes(); buildplacements();
    st_reset();
    if(argc>3){ int l=loadfile(argv[3]); fprintf(stderr,"loaded %d\n",l); }
    else greedyfill();
    bestn=0; record();
    clock_t t0=clock();
    long iters=0;
    int saved[400];
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
        iters++;
        int cur=npieces;
        int nh=0; for(int c=0;c<NC;c++) if(isfree[c]) nh++;
        int cx,cy;
        if(nh>0 && rnd(10)<8){ int t=rnd(nh),h=-1; for(int c=0;c<NC;c++) if(isfree[c]){ if(t--==0){h=c;break;} } cx=h%N; cy=h/N; }
        else { cx=rnd(N); cy=rnd(N); }
        int R = (rnd(8)==0)? (5+rnd(4)) : (1+rnd(4));
        int x0=cx-R,y0=cy-R,x1=cx+R,y1=cy+R;
        if(x0<0)x0=0; if(y0<0)y0=0; if(x1>=N)x1=N-1; if(y1>=N)y1=N-1;
        int nsaved=0;
        for(int y=y0;y<=y1;y++)for(int x=x0;x<=x1;x++){
            int slot=grid[x+y*N];
            if(slot>=0){ saved[nsaved++]=piecepid[slot]; dounplace(slot); }
        }
        greedyfill();
        if(npieces<cur){
            int accept = (cur-npieces<=2) && (rnd(40)==0);
            if(!accept){
                while(npieces > cur-nsaved) dounplace(npieces-1);
                for(int i=0;i<nsaved;i++) doplace(saved[i]);
            }
        }
        record();
    }
    fprintf(stderr,"iters %ld\n",iters);
    printf("FINAL best %d\n",bestn);
    return 0;
}
