#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define MAXCELLS 2209
#define MAXROWS 30000
#define MAXNODES (MAXROWS*7+MAXCELLS+10)

int piece[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
int ori[8][7][2]; int nori=0;
int region[MAXCELLS][2]; int M=0;
int inreg[N*N];
int cellidx[N*N];
int rowcells[MAXROWS][7]; int nrows=0;
int firstnode[MAXROWS];

int L[MAXNODES],R[MAXNODES],U[MAXNODES],D[MAXNODES],COL[MAXNODES],ROW[MAXNODES];
int colsize[MAXCELLS+1];
int nodecnt, root;
int holes_max=4;
long long nodes_visited, node_limit;
double t_start, t_limit;
int timed_out;
int solrows[400]; int nsol;
int outrows[400];
int maxdepth_reached=0;

void add_orientation(int c[7][2]){
    int minx=99,miny=99,i,j;
    for(i=0;i<7;i++){ if(c[i][0]<minx)minx=c[i][0]; if(c[i][1]<miny)miny=c[i][1]; }
    int t[7][2];
    for(i=0;i<7;i++){t[i][0]=c[i][0]-minx;t[i][1]=c[i][1]-miny;}
    for(i=0;i<7;i++)for(j=i+1;j<7;j++) if(t[i][0]>t[j][0]||(t[i][0]==t[j][0]&&t[i][1]>t[j][1])){int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
    for(i=0;i<nori;i++){
        int same=1;
        for(j=0;j<7;j++) if(ori[i][j][0]!=t[j][0]||ori[i][j][1]!=t[j][1]){same=0;break;}
        if(same)return;
    }
    for(i=0;i<7;i++){ori[nori][i][0]=t[i][0];ori[nori][i][1]=t[i][1];}
    nori++;
}
void gen_orientations(){
    int cur[7][2],tmp[7][2],i,r;
    for(i=0;i<7;i++){cur[i][0]=piece[i][0];cur[i][1]=piece[i][1];}
    for(r=0;r<4;r++){
        for(i=0;i<7;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}
        for(i=0;i<7;i++){cur[i][0]=tmp[i][0];cur[i][1]=tmp[i][1];}
        add_orientation(cur);
        for(i=0;i<7;i++){tmp[i][0]=-cur[i][0];tmp[i][1]=cur[i][1];}
        add_orientation(tmp);
    }
}
int read_region(const char*path){
    FILE*f=fopen(path,"r");
    if(!f)return 0;
    if(fscanf(f,"%d",&M)!=1)return 0;
    for(int i=0;i<M;i++){
        if(fscanf(f,"%d %d",&region[i][0],&region[i][1])!=2)return 0;
        inreg[region[i][1]*N+region[i][0]]=1;
        cellidx[region[i][1]*N+region[i][0]]=i;
    }
    fclose(f);return 1;
}
void build_rows(){
    nrows=0;
    for(int o=0;o<nori;o++){
        int w=0,h=0;
        for(int i=0;i<7;i++){if(ori[o][i][0]+1>w)w=ori[o][i][0]+1;if(ori[o][i][1]+1>h)h=ori[o][i][1]+1;}
        for(int oy=0;oy+h<=N;oy++)for(int ox=0;ox+w<=N;ox++){
            int ok=1;
            for(int i=0;i<7;i++){
                int x=ox+ori[o][i][0], y=oy+ori[o][i][1];
                if(!inreg[y*N+x]){ok=0;break;}
                rowcells[nrows][i]=cellidx[y*N+x];
            }
            if(ok)nrows++;
        }
    }
}
void build_dlx(){
    int i,j;
    root=0;
    L[root]=root;R[root]=root;U[root]=root;D[root]=root;
    for(i=1;i<=M;i++){
        colsize[i]=0; L[i]=i-1;R[i]=i+1;U[i]=i;D[i]=i;COL[i]=i;ROW[i]=-1;
    }
    L[1]=root;R[root]=1;R[M]=root;L[root]=M;
    nodecnt=M+1;
    for(i=0;i<nrows;i++){
        int first=-1,prev=-1;
        for(j=0;j<7;j++){
            int c=rowcells[i][j]+1;
            int id=nodecnt++;
            COL[id]=c;ROW[id]=i;
            U[id]=U[c];D[id]=c;D[U[c]]=id;U[c]=id;
            colsize[c]++;
            if(first<0)first=id;
            if(prev>=0){R[prev]=id;L[id]=prev;}
            prev=id;
        }
        R[prev]=first;L[first]=prev;firstnode[i]=first;
    }
}
void cover(int c){
    L[R[c]]=L[c];R[L[c]]=R[c];
    for(int i=D[c];i!=c;i=D[i])for(int j=R[i];j!=i;j=R[j]){
        U[D[j]]=U[j];D[U[j]]=D[j];colsize[COL[j]]--;
    }
}
void uncover(int c){
    for(int i=U[c];i!=c;i=U[i])for(int j=L[i];j!=i;j=L[j]){
        colsize[COL[j]]++;U[D[j]]=j;D[U[j]]=j;
    }
    L[R[c]]=c;R[L[c]]=c;
}
int choose_column(){
    int c,chosen=-1,bestn=1<<30,count=0;
    for(c=R[root];c!=root;c=R[c]){
        int s=colsize[c];
        if(s<bestn){bestn=s;chosen=c;count=1;}
        else if(s==bestn){count++;if((rand()%count)==0)chosen=c;}
    }
    return chosen;
}
int search(int depth,int holes){
    if(timed_out)return 0;
    if(((++nodes_visited)&4095)==0){
        double el=((double)clock()-t_start)/CLOCKS_PER_SEC;
        if(el>t_limit||nodes_visited>node_limit){timed_out=1;return 0;}
    }
    if(depth>maxdepth_reached)maxdepth_reached=depth;
    if(R[root]==root){
        if(holes==holes_max){nsol=depth;for(int i=0;i<depth;i++)outrows[i]=solrows[i];return 1;}
        return 0;
    }
    int rem=0;for(int c=R[root];c!=root;c=R[c])rem++;
    if(holes+(rem%7)>holes_max)return 0;
    int c=choose_column(); if(c<0)return 0;
    static int rws[5000];int nr=0;
    for(int i=D[c];i!=c;i=D[i])rws[nr++]=ROW[i];
    for(int i=nr-1;i>0;i--){int j=rand()%(i+1);int t=rws[i];rws[i]=rws[j];rws[j]=t;}
    for(int k=0;k<nr;k++){
        int rr=rws[k];int id=firstnode[rr];
        solrows[depth]=rr;
        int j;
        for(j=id;;j=R[j]){cover(COL[j]);if(R[j]==id)break;}
        if(search(depth+1,holes))return 1;
        for(j=L[id];;j=L[j]){uncover(COL[j]);if(j==id)break;}
    }
    if(holes<holes_max){
        cover(c);
        if(search(depth,holes+1))return 1;
        uncover(c);
    }
    return 0;
}
int main(int argc,char**argv){
    if(argc<2){fprintf(stderr,"usage: regionsolve regionfile [time] [seed] [holes]\n");return 1;}
    if(!read_region(argv[1])){fprintf(stderr,"read fail\n");return 1;}
    gen_orientations();build_rows();
    int maxtime=argc>2?atoi(argv[2]):30;
    int seed0=argc>3?atoi(argv[3]):1;
    if(argc>4)holes_max=atoi(argv[4]);
    fprintf(stderr,"M %d rows %d holes %d\n",M,nrows,holes_max);
    double global_start=((double)clock())/CLOCKS_PER_SEC;
    int attempts=0;
    for(int seed=seed0;;seed++){
        double now=((double)clock()-global_start)/CLOCKS_PER_SEC;
        if(now>maxtime)break;
        srand(seed);build_dlx();
        nodes_visited=0;timed_out=0;maxdepth_reached=0;
        t_start=((double)clock())/CLOCKS_PER_SEC;
        t_limit=maxtime-now;
        node_limit=50000000LL;
        int found=search(0,0);
        attempts++;
        if(found){
            fprintf(stderr,"FOUND seed %d attempts %d nodes %lld\n",seed,attempts,nodes_visited);
            FILE*f=fopen("region_solution.txt","w");
            for(int i=0;i<nsol;i++){
                int rr=outrows[i];
                for(int j=0;j<7;j++){
                    int ci=rowcells[rr][j];
                    fprintf(f,"%d %d ",region[ci][0],region[ci][1]);
                }
                fprintf(f,"\n");
            }
            fclose(f);
            printf("FOUND %d\n",nsol);
            return 0;
        }
        fprintf(stderr,"seed %d nodes %lld maxdepth %d\n",seed,nodes_visited,maxdepth_reached);
    }
    printf("NONE\n");return 1;
}
