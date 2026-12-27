# TFM3D

평평한 젤 위 세포의 2.5D TFM(3방향 변위와 3방향 힘) MATLAB 패키지.
3D 비드 스택 + 3D 기준 스택 → 3D 정합 → 3D 추적 → 3방향 힘 → 3D 뷰어.

> **검증 상태**: 계산부와 패키지 단계는 Octave 8.4에서 가상 데이터로 시험했다. **MATLAB에서는 아직 실행하지 않았고**, 설정 창(GUI)과 실제 `MovieData`, 실제 현미경 영상도 시험하지 않았다.

## 설치
연구실 저장소 세 개를 나란히 받는다. path에 없어도 `setupTFM3D`가 `../../common`, `../../extern`에서 필요한 폴더를 찾는다.
- `applications/TFM3D`: 이 패키지
- `common`: MovieData와 공용 3D 함수 `registerStack3D`, `trackTemplates3D`, `subpixelPeak3D`, `detectVectorFieldOutliers3D`
- `extern/threejs`: 뷰어가 쓰는 three.js(MIT)

## 바로 해보기 (영상 불필요)
```matlab
cd applications/TFM3D
setupTFM3D
demo_TFM3D      % 가상 실험 → 추적 → 힘 → 정답 비교 → 3D 뷰어 (Octave 1 스레드에서 약 2분)
```
결과는 현재 폴더의 `TFM3D_demo/`에 저장된다. 필수 toolbox는 없으며, Parallel Computing Toolbox가 있으면 추적이 병렬로 돈다.

## 시작 화면 (GUI)
```matlab
setupTFM3D
TFM3DGUI          % 새 영화를 만들거나 movieData.mat를 연다
TFM3DGUI(MD)      % 이미 있는 MovieData로 시작 (movieSelectorGUI로 만든 것도 가능)
```
1. **영상**: 새 영화면 폴더를 고른다. 기존 MD면 비드 채널과 세포 채널을 고른다. 영상이 없으면 **Example data**를 누르면 가상 영상을 만들고 칸을 모두 채운다.
2. **값**: 현미경 값은 MD에 저장된다. MD에 이미 있는 값은 잠겨 있고, 비어 있는 값만 입력한다.
3. **Check images**: 크기를 확인하고 비드를 찾아 위·옆 모습을 보여준다. 옆 모습에서 세포가 점선(젤 표면) 위에 있어야 한다.
4. **Run all steps**: 전체 계산 후 3D 뷰어를 연다. **Open step window**: 단계별 설정과 실행 창(`packageGUI`)을 연다.

| 창의 칸 | MD에 저장되는 곳 |
|---|---|
| Pixel size, Z step, Time interval | `pixelSize_`, `pixelSizeZ_`, `timeInterval_` |
| Numerical aperture, Camera bit depth | `numAperture_`, `camBitdepth_` |
| Bead emission | 비드 채널의 `emissionWavelength_` |
| 비드·세포 채널, 기준 스택, 젤, 계산 방법 | `TFM3DPackage` 각 Process의 `funParams_` |

NA와 비드 파장은 `Estimate from NA`로 비드 sigma의 첫 추정값을 구하는 데만 쓰고, 힘 계산에는 직접 들어가지 않는다.
다시 실행하면 설정이 바뀐 단계와 그 이후만 계산한다. 결과 폴더에 이미 `movieData.mat`가 있으면 새 영화로 덮어쓰지 않는다.

## 가상 스택으로 시험
```matlab
setupTFM3D
s = tfm3dSyntheticParams();  s.YoungModulus = 1500;  s.gelThickness = 10;  s.beadPhotons = 120;
d = tfm3dMakeSynthetic(s,'myTest');          % TIFF 저장. 정답은 d.truth
p = tfm3dDefaultParams();    p.YoungModulus = 1500;  p.gelThickness = 10;
p.method = 'FastBEM';        p.forceMask = d.mask;
out = tfm3dRun(d.ref,d.beads,p);
tfm3dScore(out.force(end),d.truth,d.truth.forceScale(end))
```
가상 데이터의 변위는 실공간 적분으로, 역계산과 다른 코드로 만든다.

## 실제 데이터 (연구실 MovieData 방식)
```matlab
MD = setupTFM3DPackage(beadDir, refPath, outDir, pixelSize_nm, zStep_nm, dt_s, cellDir);  % cellDir 생략 가능
runTFM3DPackage(MD)               % 또는 MD.packages_{1}.GUI(MD)
```
- 연구실 `common` 전체(MovieData, Process, Package)가 path에 있어야 한다.
- `movieSelectorGUI`의 패키지 목록에서도 고를 수 있다.
- 시간점마다 multi-page TIFF 1개, **파일이 2개 이상** 필요하다. 1개뿐이면 MovieData가 z를 시간으로 읽는다. 시간점이 하나면 `tfm3dReadTiff`와 `tfm3dRun`을 쓴다.
- 기준 스택은 같은 크기의 multi-page TIFF.
- **`zUp` 확인**: 마지막 슬라이스가 세포 쪽이면 1, 유리 쪽이면 -1. 틀리면 힘의 위아래가 뒤집힌다.

| 단계 | Process | 2D 패키지와 다른 점 |
|---|---|---|
| 1 | StageDriftCorrection3D | xyz 병진 |
| 2 | DisplacementFieldCalculation3D | 3D 상자, 국소 변형률까지 맞춤 |
| 3 | DisplacementFieldCorrection3D | 3성분 이상치 검사와 재추적 |
| 4 | ForceFieldCalculation3D | 3성분, 젤 두께와 비드 깊이 반영 |
| 5 | StrainEnergyCalculation3D | 전단력, 위/아래 힘, 에너지 → CSV |
| 6 | Viewer3D | HTML 3D 뷰어, VTK(선택) |

## 3D 표시 방식
MATLAB `plot3`/`patch` 대신 **MATLAB이 HTML 파일 하나를 쓰고 WebGL(GPU)로 그린다**(`tfm3dViewer`).
- 비드와 세포의 볼륨 렌더링, 변형된 젤 표면, 3D 화살표, 시간 재생, 단면 자르기, PNG 저장
- 인터넷, MATLAB, 설치 없이 브라우저에서 열리므로 공동연구자에게 파일 하나만 보내면 된다
- 큰 스택은 화면용으로만 192×192×64로 줄인다(`maxVoxels`). 계산에는 원본을 쓴다
- 논문용 렌더링은 `tfm3dExportVTK`로 내보내 ParaView에서 한다(파일 생성까지만 확인, ParaView에서 열어보지는 않음)

## 중요한 설정 (`tfm3dDefaultParams.m`)
| 이름 | 기본값 | 설명 |
|---|---|---|
| `method` | FTTC | **세포 마스크가 있으면 FastBEM 권장** |
| `regMethod` | CV | 2D 패키지처럼 하려면 `Lcurve` |
| `gelThickness` | Inf | 젤이 세포 크기보다 얇으면 실제 두께(µm) |
| `psfSigma` | [0.16 0.45] | 비드 영상의 sigma [xy z] µm. 현미경에 맞춘다 |
| `templateSize` | [2.4 2.4 3.0] | 비드가 성기면 키운다 |
| `maxSearch` | [3.2 3.2 2.4] | 최대 변위보다 크게 |

## 가상 데이터 결과
최대 전단 2000 Pa, 최대 법선 800 Pa. 오차 = |복원 − 정답| / |정답|, 회복률 = adhesion에서 복원된 힘의 비율. 각 값은 전단 / 법선.

| 조건 | 오차 | 상관 | 회복률 |
|---|---|---|---|
| 표준, FTTC | 0.50 / 0.52 | 0.88 / 0.88 | 61% / 39% |
| 표준, BEM + 마스크 | 0.37 / 0.40 | 0.93 / 0.92 | 87% / 58% |
| 젤 두께 10 µm, BEM | 0.36 / 0.41 | 0.93 / 0.92 | 88% / 58% |
| 비드가 2 µm 깊이까지, BEM | 0.54 / 0.47 | 0.86 / 0.89 | 87% / 77% |
| 비드가 많고 3 µm 깊이까지, BEM | 0.47 / 0.43 | 0.89 / 0.91 | 89% / 84% |
| 무른 젤 1.5 kPa, 최대 변위 1.9 µm, BEM | 0.57 / 0.47 | 0.83 / 0.88 | 61% / 53% |
| ν = 0.5, 어두운 비드, BEM | 0.44 / 0.50 | 0.92 / 0.87 | 103% / 77% |

추적 오차(SD)는 약 x 5, y 5, z 9 nm. 힘이 없으면 60 Pa 미만으로 나온다.
시드 4개를 더 돌리면 표준 조건 BEM의 전단 회복률은 98–110%, 법선은 71–96%였다.

다시 확인: `addpath tests; test_elasticity; test_tracking; test_pipeline` (`test_pipeline(k)`는 k번 조건만).

## 한계
- **힘은 작게 나오는 경향이 있다.** FTTC와 법선 힘에서 특히 심하다. 조건 간 비교는 같은 설정으로 한다.
- 변형률이 100%를 넘는 adhesion 바로 옆 비드는 추적되지 않아 제외된다. 이런 데이터는 선형 탄성 가정도 벗어난다.
- 정합은 병진만 한다. 젤의 회전, 기울기, 팽윤은 보정하지 않는다.
- 가상 데이터에는 굴절률 차이로 인한 z 왜곡, 비드 뭉침, 광표백이 없다. 실제 오차는 더 클 수 있다.
- 세포가 젤 속에 있는 완전한 3D TFM은 없다. 1–3단계는 재사용할 수 있지만 4단계는 유한요소법이 필요하다.

계산 방법: `doc/THEORY.md`. 뷰어 화면은 `viewer/tfm3dViewer.js`를 고치면 바로 바뀐다(빌드 불필요).
