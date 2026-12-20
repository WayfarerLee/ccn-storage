// 다섯 가지 탐색 방법의 비교 실험(논문 Table 4.6 가운데 "같은 시도 횟수")을 그대로 다시 실행한다.
//
// 입력  : n K 반복 횟수 / n x n 가중치(부류 사이의 비적합 쌍 수)
// 출력  : 반복 번호, 난수의 씨앗, 방법, 남은 비적합 쌍, 부류의 군(0~9 A~Z a~l)
// 난수와 시도 횟수(65,536회)가 정해져 있으므로 같은 계산기에서는 언제나 같은 답이 나온다.
// 30 ms 동안 실행하는 실험은 계산기의 속도에 따라 달라지므로 다시 실행하지 않고 저장된 배치만 다시 채점한다.
#define _CRT_SECURE_NO_WARNINGS
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>
using namespace std;

const int MAXN = 200, MAXK = 49;
int n, k, W[MAXN][MAXN], near_[MAXN][MAXN], degree[MAXN];
int H[MAXK], D[MAXN][MAXK], tabu[MAXN][MAXK], z[MAXN], cost_;
uint32_t state;

uint32_t rnd() { state ^= state << 13; state ^= state >> 17; state ^= state << 5; return state; }
double unit() { return (rnd() + .5) * 2.3283064365386963e-10; }

void change(int i, int b) {                              // 부류 i를 군 b로 옮긴다
    int a = z[i];
    cost_ += D[i][b] - D[i][a];
    z[i] = b; H[a]--; H[b]++;
    for (int t = 0; t < degree[i]; t++) { int j = near_[i][t]; D[j][b] += W[i][j]; D[j][a] -= W[i][j]; }
}

void init() {
    fill(H, H + k, 0); cost_ = 0;
    for (int i = 0; i < n; i++) {
        H[z[i]]++; fill(D[i], D[i] + k, 0); fill(tabu[i], tabu[i] + k, 0);
        for (int t = 0; t < degree[i]; t++) { int j = near_[i][t]; D[i][z[j]] += W[i][j]; }
        cost_ += D[i][z[i]];
    }
    cost_ /= 2;
}

int main() {
    int repeats;
    if (scanf("%d %d %d", &n, &k, &repeats) != 3 || n > MAXN || k >= MAXK || k < 2) return 2;
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
        if (scanf("%d", &W[i][j]) != 1) return 2;
        if (W[i][j]) near_[i][degree[i]++] = j;
    }
    const char* names[] = {"SA", "TA", "TS", "ILS", "GLS"};
    const char* digits = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijkl";
    const int proposals = 65536;
    for (int rep = 0; rep < repeats; rep++) {
        uint32_t seed = 20261215u + rep * 374761393u;
        state = seed;
        vector<int> initial(n), best;                    // 한 반복의 다섯 방법은 같은 처음 배치에서 시작한다
        for (int i = 0; i < n; i++) initial[i] = i < k ? i : rnd() % k;
        for (int i = n - 1; i > 0; i--) swap(initial[i], initial[rnd() % (i + 1)]);
        for (int idx = 0; idx < 5; idx++) {
            int method = (idx + rep) % 5;
            state = seed ^ 0x9e3779b9;
            copy(initial.begin(), initial.end(), z); best = initial; init();
            int low = cost_, p = 0, last = 0, picks = 0, sweep = 0, sel = -1, take = -1, swapid = -1, price = 10000000, wait = 0;
            while (p < proposals) {
                double r = p / double(proposals);
                int i = rnd() % n, a = z[i], b = rnd() % (k - 1); if (b >= a) b++;
                int j = rnd() % n; if ((rnd() & 3) || z[j] == a) j = -1; else b = z[j];      // 넷에 한 번은 두 부류를 맞바꾼다
                if (j < 0 && H[a] == 1) { j = 0; while (z[j] != b) j++; }                     // 군이 비지 않게 한다
                int d = D[i][b] - D[i][a] + (j < 0 ? 0 : D[j][a] - D[j][b] - 2 * W[i][j]);
                bool accept = false; double u = unit(); p++;
                if (method < 2) { double T = 25. * exp(-5. * r); accept = d <= 0 || (method == 0 ? u < exp(-d / T) : d <= T); }
                if (method == 2) {                                                           // 96개 가운데 가장 나은 이동을 고른다
                    if ((cost_ + d < low || (tabu[i][b] <= sweep && (j < 0 || tabu[j][a] <= sweep))) && d < price) { price = d; sel = i; take = b; swapid = j; }
                    if (++picks == 96) {
                        if (sel >= 0) { i = sel; b = take; j = swapid; a = z[i]; tabu[i][a] = sweep + 12; if (j >= 0) tabu[j][b] = sweep + 12; accept = true; }
                        price = 10000000; sel = -1; sweep++; picks = 0;
                    }
                }
                if (method == 3 || method == 4) accept = d <= 0;
                if (method == 3 && wait > 0) { wait--; accept = true; }
                if (accept) {
                    change(i, b); if (j >= 0) change(j, a);
                    if (cost_ < low) { low = cost_; best.assign(z, z + n); last = p; }
                }
                if (method == 3 && p - last >= 4096) { copy(best.begin(), best.end(), z); init(); last = p; wait = 6; }
            }
            printf("%d %u %s %d ", rep, seed, names[method], low);
            for (int g : best) putchar(digits[g]);
            putchar('\n');
        }
    }
    return 0;
}
