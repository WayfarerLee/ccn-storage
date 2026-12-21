// 부류를 K개 군에 나눌 때 비적합 쌍이 target개보다 적은 방법이 있는지 빠짐없이 찾는다 (K = 2~4).
//
// 입력: n K target part parts depth / anchor 0·공통 단위 n개 / 부류 사이의 비음수 정수 비용 n×n
// 기존의 공통 단위 1은 기준 집합의 내부 비용이 정확히 1일 때 쓴다.
// 4군 가중 검산은 내부 비용의 공통 하한 u>1을 준다. (2)의 양변에 u를 곱한다.
// 출력: "complete part parts nodes frontier" 이면 그런 방법이 없다. "found ..." 이면 반례의 배치이다.
//
// 한 갈래를 버리는 근거는 다음 네 가지뿐이며 모두 정수로 계산한다.
//  (1) 이미 정한 부류 때문에 드는 값: 정하지 않은 부류마다 가장 싼 군의 값을 더한다.
//  (2) 기준 집합(anchor)은 크기 1인 부류이고 서로 모두 비적합하다. g군에 m개가 들어가면 m(m-1)/2쌍이 생기고,
//      모든 정수 m, h에서 m(m-1)/2 >= h*m - h(h+1)/2 이므로 군마다 값 h를 얹어 하한을 높인다.
//  (3) 같은 군을 가장 싼 군으로 가진 두 부류 x, y는 둘 다 그 군에 남으면 A[x][y]쌍이 생기고,
//      하나라도 떠나면 그 부류의 (둘째로 싼 값 - 가장 싼 값)을 낸다. 둘 중 작은 값만큼 하한을 높이고 그만큼 쓴 것으로 적는다.
//  (4) 떠날 때의 손해가 남은 관계의 합 이상이면 가장 싼 군에 두어도 손해가 없고, 남은 여유보다 크면 떠날 수 없다.
#include <cstdio>
#include <cstdlib>
#include <algorithm>
const int N = 200;
int n, target, part, parts, depth, A[N][N], anchor[N], rest[N], order_[N], group_[N], unit = 1;
long long nodes = 0, frontier = 0;

template <int K, bool weighted = false> struct Search {
    int cost[N][K] = {};
    static void two(const int* p, int& g, int& a, int& b) {          // 가장 싼 군 g, 그 값 a, 둘째 값 b
        g = 0; for (int j = 1; j < K; j++) if (p[j] < p[g]) g = j;
        a = p[g]; b = 1 << 29; for (int j = 0; j < K; j++) if (j != g) b = std::min(b, p[j]);
    }
    void visit(int len, int paid, int used) {
        const int step = weighted ? unit : 1;
        if (n - len == depth && frontier++ % parts != part) return;
        ++nodes;
        if (!len) { printf("found %d", paid); for (int i = 0; i < n; i++) printf(" %d", group_[i]); puts(""); exit(3); }
        int low[N], cap[N], pref[N], h[K] = {}, sum = paid, anchors = 0;
        for (int i = 0; i < len; i++) {
            int t = order_[i], b; two(cost[t], pref[t], low[t], b); cap[t] = b - low[t];
            if ((sum += low[t]) >= target) return;                                        // (1)
            if (anchor[t]) { anchors++; int w = 0; for (int j = 1; j < K; j++) if (cost[t][j] + step*h[j] < cost[t][w] + step*h[w]) w = j; h[w]++; }
        }
        const int slack = target - 1 - sum;
        int pick = -1, size = -1; bool forced = false;
        for (int i = 0; i < len; i++) { int t = order_[i]; if (cap[t] >= rest[t] && rest[t] > size) { forced = true; pick = i; size = rest[t]; } }   // (4)
        if (!forced) {
            int left = slack;
            if (anchors > 1) {                                                             // (2)
                for (int g = 0; g < K; g++) left += step * h[g] * (h[g] + 1) / 2;
                for (int i = 0; i < len; i++) if (anchor[order_[i]]) {
                    int t = order_[i], v[K], a, b; for (int j = 0; j < K; j++) v[j] = cost[t][j] + step*h[j];
                    two(v, pref[t], a, b); cap[t] = b - a; left -= a - low[t];
                }
                if (left < 0) return;
            }
            int list[K][N], m[K] = {};
            for (int i = 0; i < len; i++) {                                                // (3)
                int x = order_[i], g = pref[x], *row = A[x], k = 0;
                if (cap[x] <= 0) continue;
                for (int q = 0; q < m[g]; q++) {
                    int y = list[g][q], w = row[y];
                    if (cap[x] > 0 && w && !(anchors > 1 && anchor[x] && anchor[y])) {
                        int s = std::min(w, std::min(cap[x], cap[y])); cap[x] -= s; cap[y] -= s; if ((left -= s) < 0) return;
                    }
                    if (cap[y] > 0) list[g][k++] = y;
                }
                m[g] = k; if (cap[x] > 0) list[g][m[g]++] = x;
            }
            for (int i = 0; i < len; i++) { int t = order_[i]; if (cap[t] > left && rest[t] > size) { forced = true; pick = i; size = rest[t]; } }    // (4)
        }
        if (!forced) {                                                                     // 관계가 많고 값 차이가 뚜렷한 부류부터 정한다
            int best = -(1 << 30);
            const int penalty = weighted ? 400000000 : 500000; // 정렬에만 사용한다.
            for (int i = 0; i < len; i++) { int t = order_[i], g, a, b; two(cost[t], g, a, b); int r = rest[t] + std::min(3 * (b - a), 2 * rest[t]) - (anchor[t] ? penalty : 0); if (r > best) { best = r; pick = i; } }
        }
        int t = order_[pick], *row = A[t]; --len; std::swap(order_[pick], order_[len]);
        for (int i = 0; i < len; i++) rest[order_[i]] -= row[order_[i]];
        const int g0 = forced ? pref[t] : 0, g1 = forced ? g0 + 1 : std::min(K, used + 1);  // 아직 빈 군끼리는 같으므로 하나만 본다
        for (int g = g0; g < g1; g++) {
            if (cost[t][g] - low[t] > slack) continue;
            group_[t] = g; for (int i = 0; i < len; i++) cost[order_[i]][g] += row[order_[i]];
            visit(len, paid + cost[t][g], std::max(used, g + 1));
            for (int i = 0; i < len; i++) cost[order_[i]][g] -= row[order_[i]];
        }
        for (int i = 0; i < len; i++) rest[order_[i]] += row[order_[i]];
        std::swap(order_[pick], order_[len]);
    }
};
static int get() {
    long long x;
    if (scanf("%lld", &x) != 1 || x < 0 || x >= (1LL << 31)) { puts("bad input"); exit(2); }
    return int(x);
}
int main() {
    n = get(); int K = get(); target = get(); part = get(); parts = get(); depth = get();
    if (n < 1 || n >= N || parts < 1 || part < 0 || part >= parts || depth < 0 || depth >= n) { puts("bad input"); return 2; }
    for (int i = 0; i < n; i++) {
        anchor[i] = get(); order_[i] = i; if (anchor[i]) unit = anchor[i];
    }
    // 비용·하한은 간선 가중치 총합 이하다. h 보정항의 곱셈과 누적에도 여유를 둔다.
    if ((unit > 1 && K != 4) || target >= (1 << 30) || 1LL*unit*n*(n+1) >= (1LL << 30)) return 2;
    long long total = 0;
    for (int i = 0; i < n; i++) {
        if (anchor[i] && anchor[i] != unit) return 2;
        long long degree = 0;
        for (int j = 0; j < n; j++) {
            A[i][j] = get();
            degree += A[i][j];
            if (i < j) total += A[i][j];
        }
        // two()의 초기값을 넘지 않고 순위식 3*(b-a)도 int 안에 든다.
        if (degree + 1LL*unit*n >= (1LL << 29) || total >= (1LL << 30)) return 2;
        rest[i] = int(degree);
    }
    for (int i = 0; i < n; i++) for (int j = 0; j < i; j++)
        if (A[i][j] != A[j][i] || (anchor[i] && anchor[j] && (unit == 1 ? A[i][j] != 1 : A[i][j] < unit))) return 2;
    for (int i = 0; i < n; i++) if (A[i][i]) return 2;
    if (unit > 1) (new Search<4, true>)->visit(n, 0, 0);
    else if (K == 2) (new Search<2>)->visit(n, 0, 0); else if (K == 3) (new Search<3>)->visit(n, 0, 0); else if (K == 4) (new Search<4>)->visit(n, 0, 0); else return 2;
    printf("complete %d %d %lld %lld\n", part, parts, nodes, frontier);
}
