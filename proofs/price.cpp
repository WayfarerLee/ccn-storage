// 부류마다 값 W가 붙어 있을 때, 한 군 S의  (W의 합) - d x (S 안의 비적합 쌍) - (S에 정해 둔 세 부류 중 둘 이상이 들면 내는 벌점)
// 이 어떤 S에서도 limit을 넘지 않는지 빠짐없이 확인한다. 넘지 않으면 K개 군을 모두 더해
//      비적합 쌍 >= (W의 합 - 벌점의 합 - K x limit) / d   가 성립한다.
//
// 입력: n d limit near count / W n개 / anchor 0·1 n개 / 부류 사이의 비적합 쌍 수 n×n / (벌점 a b c) count줄
// 출력: "ok nodes maximum" 이면 한도가 성립한다. "failed 값 부류..." 이면 한도를 넘는 군이 있다(기준 집합의 부류는 적지 않는다). near >= 0 이면 값이 limit-near 이상인 군을 "set 부족분 부류..." 로 모두 적는다.
//       (적힌 부류에 기준 집합에서 가장 좋은 것을 더했을 때의 값이다.)
//
// 버리는 근거. g[i]는 지금까지 고른 부류와 함께 둘 때 i를 더하여 얻는 값이다.
//  (1) 기준 집합은 크기 1이고 서로 모두 비적합하다. 그 안에서 l개를 고르면 값은 큰 것부터 l개의 합 - d*l(l-1)/2 이하이다.
//  (2) 기준 집합 밖의 부류 a는 기준 집합 가운데 absent[a]개와만 비적합하지 않다. l개를 고르면 적어도 l-absent[a]개와 비적합하다.
//  (3) 기준 집합 밖의 두 부류 a, b에 min(g[a], g[b], d*A[a][b])를 한 번 물린다. 하나라도 빠지면 그 값을, 둘 다 들면 비적합 쌍의 값을 잃는다.
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <vector>
#include <functional>
using I = long long;
const int N = 200;
int n, count_, absent[N], chosen[N]; bool anchor[N];
I d, limit_, near_, W[N], A[N][N], cheapest[N], nodes = 0, maximum = 0;
struct Fine { I w; int v[3]; int in = 0; }; std::vector<Fine> fine; std::vector<int> touch[N]; std::vector<int> anchors;
struct Level { int m; int v[N]; I g[N], prefix[N]; } level[N];

static I outside(Level& L, int l, bool save) {                                              // (2), (3)
    I sum = 0, left[N];
    for (int i = 0; i < L.m; i++) {
        int a = L.v[i]; I x = std::max(I(0), L.g[a] - cheapest[a] * std::max(0, l - absent[a]));
        for (int j = 0; j < i && x > 0; j++) if (left[j]) { I s = std::min(std::min(A[a][L.v[j]], left[j]), x); x -= s; left[j] -= s; }
        left[i] = x; sum += x; if (save) L.prefix[i] = sum;
    }
    return sum;
}
static void visit(int deep, I base) {
    ++nodes; Level& L = level[deep]; std::vector<I> q;
    for (int c : anchors) if (L.g[c] > 0) q.push_back(L.g[c]);
    std::sort(q.begin(), q.end(), std::greater<I>());
    std::vector<I> z(1, base); for (size_t l = 0; l < q.size() && q[l] > d * I(l); l++) z.push_back(z.back() + q[l] - d * I(l));   // (1)
    const I value = z.back(), need = near_ < 0 ? limit_ + 1 : limit_ - near_; maximum = std::max(maximum, value);
    if (value > limit_) { printf("failed %lld", value); for (int i = 0; i < deep; i++) printf(" %d", chosen[i]); puts(""); exit(3); }
    if (near_ >= 0 && value >= need) { printf("set %lld", limit_ - value); for (int i = 0; i < deep; i++) printf(" %d", chosen[i]); puts(""); }
    I s = outside(L, 0, true); bool alive = false;
    for (size_t l = 0; l < z.size() && !alive; l++) alive = z[l] + (l ? outside(L, int(l), false) : s) >= need;
    if (!alive) return;
    Level& U = level[deep + 1];
    for (int i = L.m - 1; i >= 0 && value + L.prefix[i] >= need; i--) {                     // i를 넣고, i보다 뒤의 부류는 넣지 않는다
        int a = L.v[i]; I pay = 0; chosen[deep] = a;
        for (int f : touch[a]) if (++fine[f].in == 2) pay += fine[f].w;
        U.m = 0;
        for (int j = 0; j < i; j++) { int b = L.v[j]; I w = L.g[b] - A[a][b]; if (w >= (near_ < 0 ? 1 : -near_)) { U.v[U.m++] = b; U.g[b] = w; } }
        for (int c : anchors) U.g[c] = L.g[c] - A[a][c];
        visit(deep + 1, base + L.g[a] - pay);
        for (int f : touch[a]) fine[f].in--;
    }
}
static I get() { I x; if (scanf("%lld", &x) != 1) { puts("bad input"); exit(2); } return x; }
int main() {
    n = int(get()); d = get(); limit_ = get(); near_ = get(); count_ = int(get());
    if (n < 1 || n >= N - 1 || d < 1 || limit_ < 0) { puts("bad input"); return 2; }
    for (int i = 0; i < n; i++) if ((W[i] = get()) < 0) return 2;
    for (int i = 0; i < n; i++) if ((anchor[i] = get() != 0)) anchors.push_back(i);
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) A[i][j] = d * get();
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) if (A[i][j] != A[j][i] || A[i][j] < 0 || (i == j && A[i][j]) || (anchor[i] && anchor[j] && i != j && A[i][j] != d)) { puts("bad input"); return 2; }
    for (int f = 0; f < count_; f++) { Fine x; x.w = get(); for (int& v : x.v) { v = int(get()); if (v < 0 || v >= n || anchor[v]) return 2; touch[v].push_back(f); } fine.push_back(x); }
    for (int a = 0; a < n; a++) { cheapest[a] = I(1) << 55; for (int c : anchors) if (A[a][c]) cheapest[a] = std::min(cheapest[a], A[a][c]); else absent[a]++; if (cheapest[a] == I(1) << 55) cheapest[a] = 0; }
    Level& L = level[0]; L.m = 0; std::vector<I> key(n, 0);
    for (int a = 0; a < n; a++) { L.g[a] = W[a]; if (!anchor[a] && W[a]) L.v[L.m++] = a; }
    for (int i = 0; i < L.m; i++) { int a = L.v[i], k = 0; for (int j = 0; j < L.m; j++) k += A[a][L.v[j]] != 0; key[a] = 50 * W[a] + 27 * d * k; }
    std::sort(L.v, L.v + L.m, [&](int a, int b) { return key[a] != key[b] ? key[a] < key[b] : a < b; });
    visit(0, 0); printf("ok %lld %lld\n", nodes, maximum);
}
