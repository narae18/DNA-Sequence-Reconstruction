# 🧬 BitFM — 비트 패킹 BWT/FM-Index 기반 DNA 서열 재구성 프로젝트

> Reference Genome을 활용해, 잘게 쪼개진 Read들로부터 원본 DNA 서열을 복원하는 C++ 프로젝트입니다.
> A/C/G/T를 **2bit로 패킹**하고 **XOR + popcount 비트 연산**으로 탐색을 가속했습니다.

동국대학교 팀 프로젝트 (5팀 최이손권) · 권준일, 손성준, 최나래

<a href="https://canva.link/2g091e15hbp8vwp">
  <img src="https://img.shields.io/badge/보고서%20바로보기-4285F4?style=for-the-badge&logo=googlechrome&logoColor=white">
</a>


## 1. 한눈에 보기

| 항목 | 결과 |
|---|---|
| 염기 저장 메모리 | char(8bit) 대비 **75% 절약** (2bit 인코딩) |
| Trivial 전수검색 대비 속도 | Pigeonhole 적용 시 **851.9배**, 통합 파이프라인은 **160.4배** (독립 reads 기준) |
| 매핑 위치 기준 불일치 | **0개** (커버된 99,943개 위치) |
| 전체 genome 복원 정확도 | **99.94%** (분모 = 전체 genome 100,000bp) |
| BWT 인덱스 크기 | 866KB (100,000bp 기준) |

---

## 2. 문제 정의

시퀀싱 장비는 DNA 전체를 한 번에 읽지 못하고, 짧게 쪼갠 조각(**Read**)들을 출력합니다.
이 프로젝트의 목표는 **이 Read들을 조합해 원본 염기 서열을 복원**하는 것입니다.

인간 genome은 개인 간 차이가 극히 일부(SNP)이므로, 전체 서열이 대략 어떻게 생겼는지는 이미 알려져 있습니다.
따라서 **Reference Genome에 각 Read가 어디에 위치하는지 찾아 매핑**하는 방식으로 접근했습니다.

---

## 3. 핵심 아이디어

### 3-1. 2bit 비트 패킹
- DNA 염기는 A, C, G, T 4종류뿐이라 `00, 01, 10, 11` 2비트로 낭비 없이 표현할 수 있습니다.
- 64bit 정수 하나에 **염기 32개**를 담을 수 있습니다.

### 3-2. 비트 연산으로 Occ 값 계산
FM-Index 탐색에서는 Occ(누적 빈도) 값을 반복해서 조회합니다. 메모리 절약을 위해 Occ를 체크포인트 방식으로 저장하므로, 체크포인트 사이 구간은 직접 세어야 합니다.

| 방식 | 체크포인트 사이 구간 계산 |
|---|---|
| 일반 BWT | 문자를 하나씩 비교하며 `rank++` |
| **비트화 BWT (본 프로젝트)** | 찾는 염기와 일치하는 비트 패턴만 1로 남기고, 필요한 길이만 마스킹한 뒤 `__popcnt64`로 1의 개수를 한 번에 계산 |

즉, 염기 32개를 CPU 연산 한 번으로 처리합니다.

---

## 4. 알고리즘 구성

본 프로젝트는 두 가지 접근을 구현하고 비교했습니다.

### A. FM-Index 기반 Mismatch-Tolerant Read Mapper (Reference 활용)

FM-Index는 **exact match 전용**이라 mismatch가 있는 실제 Read에서는 매핑률이 **49.9%**까지 떨어집니다. 이를 보완하기 위해 5단계 파이프라인을 구성했습니다.

```
Read ─▶ ① Pigeonhole 분할 ─▶ ② FM-Index 후보 탐색 ─▶ ③ Hamming Distance 검증
      ─▶ ④ MAPQ 필터링 ─▶ ⑤ Paired-end + Reverse Strand 검증 ─▶ 최종 위치
```

| 단계 | 해결하는 문제 | 방법 |
|---|---|---|
| ① Pigeonhole | mismatch가 있으면 exact match 실패 | mismatch ≤ 1이면 Read를 2등분했을 때 **최소 한 구간은 반드시 정확히 일치** → 해당 구간을 seed로 사용 |
| ② FM-Index 탐색 | 전수검색의 O(N×L) 속도 | seed를 BWT/FM-Index로 O(L)에 검색해 후보 위치 수집 |
| ③ Hamming Distance | Smith-Waterman의 O(L²) 과부하 | 2bit XOR + popcount로 O(L/32)에 mismatch 개수 계산 |
| ④ MAPQ 필터링 | 반복 서열에서 여러 위치에 매핑되는 모호성 | MAPQ 방식의 점수로 신뢰도가 낮은 후보 제거 |
| ⑤ Paired-end + Reverse Strand | DNA의 양방향 strand, 단일 Read의 불확실성 | Insert size 조건(150~600bp)과 Reverse Complement로 최종 위치 결정 |

### B. 비트화 De Bruijn Graph (Reference 불필요)

```
Read ─▶ k-mer 추출·비트화 ─▶ 그래프 구축 ─▶ Pruning ─▶ Contig 생성 ─▶ Paired-end로 연결
```

- Read를 k-mer로 나눠 `(k-1)-mer`를 노드, k-mer를 간선으로 하는 그래프를 구성합니다.
- 등장 횟수가 낮은 간선을 제거(Pruning)해 시퀀싱 오류 경로를 완화합니다.
- 분기 없는 경로를 따라 Contig를 만들고, Paired-end 정보로 연결해 최종 서열을 생성합니다.

---

## 5. 실험 환경

| 항목 | 내용 |
|---|---|
| Reference | chr22 (UCSC hg38) 앞 100,000bp |
| Read | 길이 32bp, 150,000개 (커버리지 약 48x) |
| 허용 mismatch | 1개 |
| Insert size | FM-Index 파이프라인 150~600bp / DBG 150~350bp |
| MAPQ 임계값 | 10 |
| DBG k-mer | 21 |
| 머신 | Windows 11, Intel Core Ultra 5 125H (14코어/18스레드), RAM 16GB |

입력은 Reference 길이, Read 개수(M), Read 길이(L), 허용 mismatch 수이고, 출력은 실행 시간, 매핑 속도(reads/s), 매핑된 Read 수, 매핑 성공률(정확도)입니다.

---

## 6. 실험 결과

### 6-1. 2bit 인코딩 효과

| 항목 | char (8bit) | 2bit | 개선 |
|---|---|---|---|
| 염기당 저장 공간 | 8 bit | 2 bit | **75% 절약** |
| 검증 속도 (L=32) | 3,165,401 µs | 2,987,296 µs | 약 6% 향상 |
| 검증 속도 (L=100) | 4,265,509 µs | 3,204,306 µs | 약 25% 향상 |

Read가 길수록 XOR + popcount 병렬 연산의 이점이 커집니다.

### 6-2. FM-Index 단독의 한계

| 환경 | 매핑률 |
|---|---|
| exact reads | 100% |
| mismatch reads (FM-Index 단독) | **49.9%** |

### 6-3. 알고리즘 단계별 개선 효과

| 단계 | 매핑 속도 (reads/s) | 매핑률 |
|---|---|---|
| Trivial (전수검색) | 58 | 100.0% |
| Pigeonhole (2bit) | 50,212 | 100.0% |
| Pigeonhole + HD + MAPQ | 16,217 | 99.2% |
| Paired-end | 11,772 | 93.3% |

- Pigeonhole은 Trivial 대비 **851.9배** 빠르면서 동일한 매핑률(100%)을 유지했습니다.
- MAPQ 필터링은 반복 서열 1,131개를 제거해 신뢰도를 높였고, 그 대가로 매핑률이 소폭 낮아졌습니다.
- 독립 reads 기준 공정 비교에서 통합 알고리즘은 Trivial 대비 **160.4배** 빨랐습니다 (10,279 vs 64 reads/s).

### 6-4. 정확도

| 지표 | 값 |
|---|---|
| 매핑된 위치 | 99,943개 |
| 매핑되지 않은 위치 (N 처리) | 57개 (반복 서열로 MAPQ 임계값 미만) |
| 불일치 | **0개** |
| 정확도 (분모 = 전체 genome) | 99.94% |
| 정확도 (분모 = 커버된 위치) | 100.00% |

불확실한 위치는 틀리게 채우지 않고 `N`으로 남기는 방식을 택했습니다.

### 6-5. De Bruijn Graph 결과

| 지표 | 값 |
|---|---|
| Contig 개수 / 최장 Contig / N50 | 124개 / 4,110bp / 1,340bp |
| 최종 서열 길이 | 97,481bp |
| k-mer Recall / Precision / F1 | 94.1% / 100.0% / 97.0% |
| 메모리 / 실행 시간 | 282.5MB / 11,769ms |

---

## 7. 복잡도

| 구현 항목 | 시간 복잡도 | 공간 복잡도 |
|---|---|---|
| 비트화 BWT 변환 | O(N² log N) | O(N) |
| FM Search (후보 탐색) | O(L) | O(R) |
| get_rank (Occ 계산) | O(1) | O(1) |
| Pigeonhole (mismatch 탐색) | O((k+1) × L/k × log N) | O(k) |
| Hamming Distance 검증 | O(L/32) | O(L/32) |
| Reverse Complement (2bit) | O(L/32) | O(L/32) |
| De Bruijn Graph 구성 | O(M × L) | O(M × L) |

---

## 8. 한계와 개선 방향

| 구성 요소 | 한계 | 개선 방향 |
|---|---|---|
| BWT 변환 | Suffix Array 생성이 O(N² log N)이라 인간 genome(3Gbp) 규모는 처리 불가 | SA-IS 알고리즘 (O(N)) |
| 메모리 | Occ 체크포인트 방식의 한계 | Compressed Suffix Array |
| Pigeonhole | k=1 고정, L=32가 짧아 후보가 많아짐 | k 파라미터화, 더 긴 Read 적용 |
| Hamming Distance | substitution만 처리하고 indel 불가 | Edit Distance 선택적 적용 |
| MAPQ | threshold에 민감, 표준 SAM MAPQ 공식과 완전히 동일하지 않음 | 표준 공식 적용, threshold 자동 조정 |
| Paired-end | 후보 쌍 조합이 O(P1×P2), insert size를 벗어나면 매핑 실패 | 이진 탐색, 통계 기반 동적 조정 |
| 병렬화 | 단일 스레드 | Read 매핑은 서로 독립적이라 OpenMP/std::thread 적용 용이 |
| 연계 | FM-Index와 DBG가 분리됨 | 매핑 실패 Read를 DBG로 재투입 |

### 실험의 한계
- 테스트는 100,000bp 규모의 Reference에서 수행했으며, 실제 인간 genome 규모의 성능은 검증하지 않았습니다.
- 99.94%는 전체 genome을 분모로 한 복원 비율이고, 매핑된 위치만 기준으로 하면 100%입니다.



| 이름 | 역할 |
|---|---|
| 권준일 | 비트화 BWT 기반 패턴 매핑 알고리즘 구축 |
| 손성준 | 비트화 DBG 알고리 |
| 최나래 | FM-Index 한계 극복 기술 설계/결과 비교 |
