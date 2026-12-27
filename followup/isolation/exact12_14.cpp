// Exhaustive integer separation for the 48-cell certificates. The trusted
// driver validates all dimensions, weights, graph invariants and cuts.
// 0..15 are fixed bundles, 16..47 singleton anchors, 48..n-1 optional classes.
#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <vector>
using namespace std;
using I = long long;
using Mask = unsigned long long;
constexpr int N = 180;
constexpr Mask SINGLE = ((1ULL << 48) - 1) ^ 65535ULL;
int n, width[N], cost[N][N], cnt;
I scale, cap, weight[N], gain[N], tail[N+1], bonus[768], seat[32];
Mask domain[N], bundles, color[N];
struct Triple { I penalty; int in; };
vector<Triple> triples;
vector<int> incident[N], same, apart;
int items[N], rankSeat[32];
I checked = 0;
Mask bit(int i) { return 1ULL << i; }
int countBits(Mask v) { int s=0; for (;v;v&=v-1) ++s; return s; }
I enter(int v) {
    I s=0;
    for (int j: incident[v]) if (++triples[j].in==2) s+=triples[j].penalty;
    return s;
}
void leave(int v) { for (int j: incident[v]) --triples[j].in; }

// Forced singleton cells must remain. Among the rest, sort net scores and
// subtract one scaled edge per previously selected singleton. This is exact.
I optimum(Mask forced, Mask &selected) {
    selected=forced;
    int t=0;
    I sum=0;
    for (int j=0;j<32;++j) if (forced & bit(16+j)) {
        sum+=seat[j]-scale*t;
        ++t;
    }
    for (int j:rankSeat) if (!(forced & bit(16+j))) {
        if (seat[j]<=scale*t) break;
        selected|=bit(16+j);
        sum+=seat[j]-scale*t;
        ++t;
    }
    return sum;
}

// Assign the optional classes to actual cells. An unforced singleton
// outside the current optimum requires a new conditional optimization.
bool fit(int depth, Mask forced, Mask selected, I best, I needed) {
    if (best<=needed) return false;
    if (depth==cnt) return true;
    int pick=-1, smallest=49;
    Mask avail=0;
    for (int i=depth;i<cnt;++i) {
        int v=items[i];
        Mask a=domain[v] & (bundles | SINGLE);
        for (int h=0;h<depth;++h) if (cost[v][items[h]]) a&=~color[items[h]];
        if (!a) return false;
        int room=countBits(a);
        if (room<smallest) {smallest=room; pick=i; avail=a;}
    }
    swap(items[pick],items[depth]);
    for (int pass=0;pass<2;++pass) {
        Mask choices=avail & (pass ? ~(selected|bundles) : (selected|bundles));
        while (choices) {
            Mask q=choices & -choices;
            choices-=q;
            color[items[depth]]=q;
            Mask next=forced | (q & SINGLE), chosen=selected;
            I bound=pass ? optimum(next,chosen) : best;
            if (fit(depth+1,next,chosen,bound,needed)) return true;
        }
    }
    swap(items[pick],items[depth]);
    return false;
}

struct Choice {int id; I value;};
void extend(I score, const Choice* candidates, int len, I remaining) {
    for (int j=0;j<32;++j) rankSeat[j]=j;
    sort(rankSeat,rankSeat+32,[](int a,int b){
        return seat[a]!=seat[b] ? seat[a]>seat[b] : a<b;
    });
    Mask selected;
    I extra=optimum(0,selected);
    if (score+extra+remaining<=cap) return;
    ++checked;
    if (score+extra>cap && fit(0,0,selected,extra,cap-score)) {
        puts("violated"); exit(3);
    }
    Choice next[N];
    for (int i=0;i<len;++i) {
        if (score+extra+remaining<=cap) break;
        int v=candidates[i].id;
        remaining-=candidates[i].value;
        I now=score+candidates[i].value-enter(v);
        int used=0;
        I sum=0;
        for (int j=i+1;j<len;++j) {
            int u=candidates[j].id;
            I q=candidates[j].value-scale*cost[v][u];
            // Never remove a class solely because of a triple penalty.
            // If q<=0 even before the penalty, deletion cannot lower score.
            if (q>0) {next[used++]={u,q}; sum+=q;}
        }
        if (now+sum+extra>cap) {
            items[cnt++]=v;
            for (int j=0;j<32;++j) seat[j]-=scale*cost[v][j+16];
            extend(now,next,used,sum);
            for (int j=0;j<32;++j) seat[j]+=scale*cost[v][j+16];
            --cnt;
        }
        leave(v);
    }
}

void enumerate(int v, I score, int size) {
    if (score+tail[v]+bonus[size]<=cap) return;
    if (v==16) {
        for (int mask:same) if ((bundles & mask) && (bundles & mask)!=Mask(mask)) return;
        for (int mask:apart) if ((bundles & mask)==Mask(mask)) return;
        Choice start[N];
        int len=0;
        I total=0;
        for (int j=48;j<n;++j) if (gain[j]>0 && (domain[j] & (bundles|SINGLE))) {
            start[len++]={j,gain[j]}; total+=gain[j];
        }
        if (score+total+bonus[size]<=cap) return;
        sort(start,start+len,[](Choice a,Choice b){
            return a.value!=b.value ? a.value>b.value : a.id<b.id;
        });
        for (int j=0;j<32;++j) seat[j]=weight[j+16]-scale*size;
        extend(score,start,len,total);
        return;
    }
    enumerate(v+1,score,size);
    bundles|=bit(v);
    I next=score+gain[v]-enter(v);
    for (int j=v+1;j<n;++j) gain[j]-=scale*cost[v][j];
    enumerate(v+1,next,size+width[v]);
    for (int j=v+1;j<n;++j) gain[j]+=scale*cost[v][j];
    leave(v);
    bundles^=bit(v);
}

int main() {
    int m,branches;
    if (scanf("%d%lld%lld%d%d",&n,&scale,&cap,&m,&branches)!=5 ||
        n<=48 || n>N || scale<1 || scale>1000000000LL || cap<1 || m<0 || m>1000 || branches<0 || branches>120) return 2;
    int size=0;
    for (int i=0;i<n;++i) {
        if (scanf("%lld%llu%d",&weight[i],&domain[i],&width[i])!=3 ||
            width[i]<1 || width[i]>767 || weight[i]<0 || weight[i]>1000000000000LL) return 2;
        size+=width[i];
    }
    if (size!=767) return 2;
    for (int i=0;i<n;++i) for (int j=0;j<n;++j)
        if (scanf("%d",&cost[i][j])!=1 || cost[i][j]<0 || cost[i][j]>100662) return 2;
    for (int j=0;j<m;++j) {
        int a,b,c; I fee;
        if (scanf("%d%d%d%lld",&a,&b,&c,&fee)!=4 || fee<0 || fee>1000000000000LL) return 2;
        triples.push_back({fee,0});
        for (int v:{a,b,c}) {
            if (v<0 || v>=n || (v>=16 && v<48)) return 2;
            incident[v].push_back(j);
        }
    }
    for (int i=0;i<branches;++i) {
        int a;
        if (scanf("%d",&a)!=1 || a< -65535 || a>65535 || countBits(abs(a))!=2) return 2;
        if (a>0) same.push_back(a); else apart.push_back(-a);
    }
    I core[32];
    copy(weight+16,weight+48,core);
    sort(core,core+32,greater<I>());
    for (int s=0;s<=767;++s) for (int a=0;a<32;++a) bonus[s]+=max(0LL,core[a]-scale*(a+s));
    copy(weight,weight+n,gain);
    for (int j=n-1;j>=0;--j) tail[j]=tail[j+1]+((j<16||j>=48)?weight[j]:0);
    enumerate(0,0,0);
    printf("verified %lld\n",checked);
}
