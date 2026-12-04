# vegan

[English](README.md)

## Bray–Curtis · 1차 최적화

- 기존 R 전처리와 packed `dist` 구성을 유지하고, 유한한 비음수 수치형 밀집 행렬에 FP64 가속 경로를 추가했습니다.
- CPU는 거리 쌍을 독립적인 OpenMP 작업으로 나눕니다. CUDA는 거리 쌍을 장치에서 계산하고 타일 단위로 호스트에 복사합니다. 기본 백엔드는 원본이며 R 옵션으로 CPU 또는 GPU를 선택합니다.
- 4,500 × 96 입력에서 원본 1,462.4ms, OpenMP 419.5ms, CUDA 183.2ms였습니다. 20행의 실제 `dune`에서는 원본 0.154ms, GPU 1.345ms였습니다. CUDA 시간에는 전송이 포함됩니다.

## 설치 및 실행

```sh
git clone --branch bray-cpu-cuda https://github.com/ACORN0415/vegan.git
cd vegan
R CMD INSTALL .
```

`options(vegan.bray.backend = "cpu", vegan.bray.threads = 4L)`로 CPU 경로를 선택합니다. GPU 경로에는 CUDA 지원 빌드가 필요합니다. [CUDA 설치 명령](README.md#experimental-braycurtis-acceleration-in-this-fork)을 참고하세요.

## 원본과 수정본 비교

Ryzen 5 5600과 R 4.1.2에서 동일한 입력을 별도의 R 프로세스로 실행했습니다. 합성 데이터 시드는 `20261203`이며, 워밍업 1회 후 3회 실행 시간의 중앙값을 밀리초 단위로 기록했습니다. 열 이름의 숫자는 작업자 수입니다. 데이터셋 표기는 영문 문서와 동일합니다.

| 입력 | 원본 1 | 수정본 1 | 수정본 8 | 수정본 CUDA | 결과 |
| --- | ---: | ---: | ---: | ---: | --- |
| dune observed counts, 20 x 30 | 0.154 | 0.235 | 0.311 | 1.345 | 일치 |
| Absolute-normal dense, 1,200 × 48 | 44.72 | 31.26 | 22.96 | 10.96 | 일치 |
| Dense matrix with many zero values, 4500 x 96 | 1,462.39 | 876.80 | 419.51 | 183.16 | 일치 |
| Integer counts, 256 x 12 | 0.661 | 0.497 | 0.533 | 2.022 | 일치 |

반환값, 속성, 경고를 비교했습니다. 수치가 정확히 일치하지 않는 경우에는 상대 허용 오차 `1e-12` 이내인지 확인했습니다.

## 확장 최적화

22개 거리 지표가 공통 packed 순회 방식을 사용합니다. CPU 경로는 결과 검사를 순회에 통합하고 선택적으로 관측치를 재배치한 뒤 OpenMP로 거리 쌍을 분배합니다. 1,000 × 768 Manhattan 거리는 원본 421.2ms, 행 우선 배치 및 8스레드에서 61.5ms였습니다. Raup–Crick은 직렬로 실행됩니다.

[전체 프로젝트의 확장 벤치마크](https://github.com/ACORN0415/r-package-performance/blob/main/README.ko.md#확장-검증)
