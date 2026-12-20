# 평균동맥압과 맥압으로 다시 본 혈압과 백질 고신호, 혈관성 치매의 관계

2026년 12월 17일에 기존 DBP와 SBP의 공동 모형을 변환한 별도 탐색 분석이다. 투고 원고의 표 2 및 보충표 S13과 S14에는 [Pan-UK Biobank의 MAP 및 PP GWAS를 이용한 분석](../20261217_panukb_map_pp/README_ko.md)을 사용했다.

## 질문과 결과

맥압(PP)이 그대로인 상태에서 평균동맥압(MAP)이 10 mmHg 높다는 것은 수축기혈압(SBP)과 이완기혈압(DBP)이 각각 10 mmHg 높다는 뜻이다. 이 변화를 기존 두 단계 다변량 MR로 추정했다. 비교를 위해 MAP을 고정하고 PP가 10 mmHg 높은 경우도 따로 추정했다. 두 번째 변화는 SBP가 6.67 mmHg 높고 DBP가 3.33 mmHg 낮은 조합이다.

| 혈압 변화 | WMH 변화량 (95% CI) | FinnGen R13 간접 OR (95% CI) | UK Biobank 간접 OR (95% CI) |
|---|---|---|---|
| PP 고정, MAP 증가 | 0.153 (0.055–0.252) | 1.090 (1.023–1.163) | 1.097 (1.007–1.194) |
| MAP 고정, PP 증가 | 0.008 (−0.130–0.146) | 1.004 (0.928–1.087) | 1.005 (0.926–1.091) |

MAP과 PP가 각각 10 mmHg 높을 때의 간접 OR을 직접 비교했다. 두 OR의 비는 FinnGen에서 1.086 (0.953–1.236, P = 0.203), UK Biobank에서 1.092 (0.941–1.266, P = 0.233)였다. 두 결과의 차이를 확정할 수 없다. PP에 대한 결과는 평균압을 고정한 조건부 간접효과이며 기존 단일 PP 분석은 다른 질문에 답한다.

## 왜 개별 혈압에 대한 추정보다 정밀해졌나

공식은 MAP = (SBP + 2 × DBP) / 3, PP = SBP − DBP이다. 기존 공동 모형에서 추정한 첫 단계 DBP와 SBP 계수를 각각 aD와 aS라 하면, MAP 계수는 aD + aS이고 PP 계수는 (2aS − aD) / 3이다. 단독 모형의 계수를 더하면 안 된다. 두 혈압을 함께 보정하는 두 번째 단계에서 WMH 계수 b는 그대로다. 각 간접 OR은 exp(a × b)로 산출했다.

기본 모형에서 aD와 aS의 염색체별 잭나이프 추정치 사이의 상관은 −0.914였다. 따라서 두 압력이 같이 높아지는 방향의 추정 오차는 일부 상쇄된다. 이 수치는 두 혈압의 생리적 상관이나 GWAS 추정오차에 대해 가정한 상관과 다르다.

첫 단계 혈압 변이 479개, 두 번째 단계 FinnGen 473개와 UK Biobank 428개를 사용했다. Qhet과 동일 염색체를 양 단계에서 함께 제외한 22회 잭나이프, 자유도 21의 t 분포를 사용했다. 기본 오차 상관은 DBP와 SBP 사이 0.5, 혈압과 WMH 사이 0으로 두었다. 기존 첫 단계 두 변이 집합(479개와 458개)과 네 가지 오차 상관 가정을 조합했다. MAP 간접 OR의 하한이 1을 초과한 경우는 FinnGen에서 8개 중 8개, UK Biobank에서 8개 중 7개였다. PP 간접 OR은 양쪽 모두 모든 구간이 1을 포함했다. 이 조합들은 같은 데이터를 재사용하므로 독립 검증 횟수로 볼 수 없다.

## 해석의 한계와 다음 검증

- 동일한 자료와 도구변수로 기존 모형의 추정 방향을 바꾼 사후 분석이다. 별도로 MAP GWAS를 수행하거나 MAP 전용 변이를 새로 뽑지 않았다. 95% 구간과 P값은 다중검정 보정 전 수치다.
- WMH 조건부 F 통계량은 FinnGen 3.74, UK Biobank 3.89로 낮다. 두 결과가 같은 첫 단계를 공유하며, UK Biobank는 노출 GWAS에도 참여했다. 매개효과가 확립됐다고 해석하기 어렵다.
- 기존 Evangelou 자료에서 479개 변이 모두 SBP와 DBP의 보고 표본 수가 달랐다. SNP의 효과 대립유전자와 단위를 맞추면 MAP에 대한 근사 효과는 (βS + 2βD) / 3으로 계산할 수 있다. 분산은 (SE_S² + 4 SE_D² + 4 Cov(βS, βD)) / 9이다. 요약 자료가 공분산을 제공하지 않으므로 별도 가정이나 추정이 필요하다. [다중 표현형 요약통계 유도 방법](https://pmc.ncbi.nlm.nih.gov/articles/PMC5065656/)
- [Pan-UK Biobank 공개 자료](https://pan.ukbb.broadinstitute.org/downloads/)의 [표현형 목록](https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_release/phenotype_manifest.tsv.bgz)에서 MAP과 PP 모두 자동 측정, 약물 보정, 역정규변환 전 자료(auto_medadj_raw)에 유럽계 393,858명이 명시됐다. 같은 표본 수만으로 참가자 일치가 보장되지는 않는다. 직접 분석한 두 형질의 GWAS에서 변이를 다시 선정하고, 추정오차 공분산과 영상 표본 중복을 고려해 FinnGen으로 재검증할 수 있다. [MAP과 PP를 함께 모델링한 뇌졸중 MR 선행 연구](https://pmc.ncbi.nlm.nih.gov/articles/PMC7418931/)

## 재현과 파일

프로젝트 루트에서 다음 순서로 실행한다. 기존 첫 단계와 두 번째 단계의 DBP·SBP 분석 결과 18세트에 대해 원래 간접 OR과 구간의 재현성을 확인했다. 모든 잭나이프 반복에서 두 표현의 모형 예측치와 오차분산이 일치하는지도 검산했다.

```powershell
python -B analysis_history/20261217_map_pp_contrasts/check_sources.py
python -B analysis_history/20261217_map_pp_contrasts/contrasts.py
python -B analysis_history/20261217_map_pp_contrasts/compare.py
```

[기본 결과](primary_contrasts.tsv) · [민감도 분석](sensitivity.tsv) · [두 간접 OR의 비교](paired_comparison.tsv) · [잭나이프 반복값](jackknife.tsv) · [기존 GWAS의 표본 수 대조](sample_check.tsv)
