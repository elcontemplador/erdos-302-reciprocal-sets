/* Find violated odd cycles in a weighted graph of pairs. Candidate generator
   only. All candidates must be checked before being used as cutting planes.
   No dependence on this program for verifying any final result. */
#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT
#endif
#define NV 4096
#define NE 32768
#define K 48
typedef struct {int to, row, next; double length;} Arc;
static Arc arcs[6*NE];
static int begin[NV],heap[NV],idx[NV],par[NV],prev[NV],via[NV],depth[NV],size;
static double dist[NV];

static void push(int v) {
    int pos=idx[v];
    if (pos<0) pos=size++;
    while (pos>0) {
        int above=(pos-1)>>1;
        int u=heap[above];
        if (dist[u]<=dist[v]) break;
        heap[pos]=u;
        idx[u]=pos;
        pos=above;
    }
    heap[pos]=v; idx[v]=pos;
}
static int pop(void) {
    int v=heap[0],x=heap[--size],pos=0;
    while ((pos<<1)+1<size) {
        int t=(pos<<1)+1;
        if(t+1<size && dist[heap[t+1]]<dist[heap[t]]) t++;
        if(dist[heap[t]]>=dist[x]) break;
        heap[pos]=heap[t];
        idx[heap[pos]]=pos;
        pos=t;
    }
    if(size) {heap[pos]=x;idx[x]=pos;}
    idx[v]=-2;
    return v;
}
/* rows is an array of m triples of 0-based column indices. -1 for no third.
   Returns a row collection per root, record length followed by row numbers.
   Static workspace: use in a single thread only. */
EXPORT int separate(int n,int m,const int *rows,const double *x,double cutoff,
                    int *answer,int capacity) {
    if(n>NV || m>NE || n<1 || m<1 || cutoff>1.0) return -1;
    int a=0,found=0;
    for(int i=0;i<n;++i) begin[i]=-1;
    for(int i=0;i<m;++i) {
        const int*r=rows+3*i;
        int len=r[2]<0?2:3;
        for(int p=0;p<len;++p) if(r[p]<0 || r[p]>=n) return -1;
        for(int p=0;p<len;++p) for(int q=p+1;q<len;++q) {
            int u=r[p],v=r[q];
            double d=(x[u]+x[v]-1.)+(len==3?2*x[r[3-p-q]]:0.);
            if(d>=cutoff) continue;
            if(d<0.) d=0.;
            arcs[a]=(Arc){v,i,begin[u],d};begin[u]=a++;
            arcs[a]=(Arc){u,i,begin[v],d};begin[v]=a++;
        }
    }
    int left[K],right[K];
    for(int root=0;root<n && found<capacity;++root) {
        double best=cutoff;
        if(2*x[root]<=1.-best || 2*x[root]>=1.+best || begin[root]<0) continue;
        for(int v=0;v<n;++v) {idx[v]=-1;dist[v]=2.;}
        size=0;dist[root]=0.;par[root]=0;prev[root]=-1;depth[root]=0;push(root);
        int e0=-1,u0=-1,v0=-1;
        while(size) {
            int u=pop();
            if(2*dist[u]>=best+1e-10) break;
            for(int j=begin[u];j>=0;j=arcs[j].next) {
                int v=arcs[j].to;
                double length=dist[u]+arcs[j].length;
                if(idx[v]==-2) {
                    if(par[v]==par[u] && length+dist[v]<best-1.e-9) {
                        best=length+dist[v];u0=u;v0=v;e0=arcs[j].row;
                    }
                } else if(length<dist[v]-1.e-10 && 2.*length<best) {
                    prev[v]=u;via[v]=arcs[j].row;
                    par[v]=par[u]^1;depth[v]=depth[u]+1;
                    dist[v]=length;push(v);
                }
            }
        }
        if(e0==-1) continue;
        int u=u0,v=v0,l=0,r=0;
        while(u!=v && l+r<K-2) {
            if(depth[u]>depth[v]) {left[l++]=via[u];u=prev[u];}
            else {right[r++]=via[v];v=prev[v];}
        }
        if(u!=v || (l+r)%2 || l+r<2) continue;
        int*out=answer+K*found++;
        out[0]=l+r+1;out[1]=e0;
        for(int t=0;t<l;t++)out[t+2]=left[t];
        for(int t=0;t<r;t++)out[l+t+2]=right[t];
    }
    return found;
}
