# SPECK 備忘録(未着手の課題)

## 温度・圧力の時間変化に追従していない箇所

放射モデルなどと結合して温度が時間変化する場合、下記の量は初期化時の値のまま固定される。
凝集カーネルだけは対応済み(`coagulation.f90` の `set_kernel` が凝集のたびに、その時点の
温度・圧力から作り直す)。

温度が一定なら結果は変わらないはずなので、対応後は `make test` を相対誤差 1e-13
(`regress/run_regress.sh --rtol 1e-13`)で通ることを確認する。

| 量 | 現状 | 場所 | 影響 |
|---|---|---|---|
| 純物質の飽和蒸気濃度 `Csat_pure(Nspc,Nz)` | `init_condensation` で1回計算したきり | `condensation.f90`(モジュール変数。`condensation_exe` 内で H2O の平衡と `Csat(ic_H2SO4)` の計算に使用) | 最も大きい。凝結と核生成に直接効く |
| 粒子上の飽和濃度 `Csat` の S8・H2O 成分 | 初期値 `Csat_pure` のまま更新されない(H2SO4 成分だけ毎ステップ更新) | `condensation.f90` の `init_condensation` と `condensation_exe` | 上と同じ |
| 拡散の係数行列 `Afac/Bfac/Cfac` | `init_diffusion` で `Temp` と `Keddy` から作り、以後固定 | `diffusion.f90` の `set_diffusion_matrix` | スケールハイトと温度勾配の項が古くなる |
| 大気の数密度 `Cair(Nz)` | `init_vars` で `Pres/Temp/kB` から計算 | `vars.f90`。`advection.f90`(沈降速度)と `bcond.f90`(下端境界の気体濃度)が参照 | 沈降速度と下端境界値 |
| 沈降速度 `wsed` | 10⁵ s ごとに更新(`itv_sed_update`)。その間の温度・密度変化は反映されない | `advection.f90` の `set_sed_velocity` | 粘性・平均自由行程を通じて効く |
| 下端境界の気体濃度 `lb_Cgas` | `init_bcond` で `Cair(1)` から計算 | `bcond.f90` | 下端の温度・圧力が変わる場合のみ |
| `Keddy`、`wair` | 初期化時に解析式またはファイルから設定 | `vars.f90` | 力学側から与える場合は毎ステップ受け取る形にする |

### 対応方針(案)

1. `Csat_pure` を `condensation_exe` の冒頭で、渡された `Temp` から毎ステップ計算する
   (モジュール変数をやめてローカル配列にすれば、微物理の核が保存状態を持たなくなる)。
   S8・H2O の `Csat` も同じ場所で更新する。
2. `set_diffusion_matrix` を `diffusion_exe` から毎ステップ呼ぶ(または温度が変わったときだけ)。
3. `Cair` は `Pres`、`Temp` から計算する小さなルーチンにして、温度を更新する側が呼ぶ。
   `lb_Cgas` は混合比 `lb_gas_VMR` を保持しておき、`set_bcond` で `Cair(1)` を掛ける。
4. `wsed` は毎ステップ計算する(`set_sed_velocity` は軽い)。`itv_sed_update` は廃止できる。
5. 以上が済むと、`microphysics_exe` は引数の `Temp`、`Pres` だけで決まる。
   温度を外から与える入口(例: `main.f90` のループ内で `Temp` を更新する場所)を1か所に決める。

### 関連する保留事項

- 放射モデルに渡す量(タイプ別の有効半径・質量濃度・断面積など)の診断出力は未着手。
- サザーランド粘性(`&planet` の `ita_model = 1`)の既定パラメータは文献未確認。

## 凝結の潜熱(`&microphysics` の `latent_heat_flag = 1`)

粒子表面の昇温による成長抑制(Jacobson 2005, 式 16.55)は実装済み。残っている課題:

- H2O は `EqSolve_Sulf` が H2SO4 溶液との平衡で決めており、運動論的には成長しない。
  そのため現状この補正が効くのは H2SO4 と S8 だけ。水雲を扱うには、H2O を運動論的に
  成長させる粒子タイプ(`EqSolve_Sulf` を通さない経路)が必要。
- 凝結加熱による気温 `Temp` の変化は入っていない(`Temp` は固定プロファイル)。
  上の「温度・圧力の時間変化」への対応とセットで行う。まずは加熱率 `Σ L_q dc_q/dt / (ρ c_p)`
  の診断出力から。
- 換気係数(式 16.24, 16.31)は蒸気側・熱側とも未実装。落下する大きな水滴で必要。
- 潜熱 `latent_q` は定数。温度依存や、H2SO4-H2O 溶液の混合熱・同時に取り込まれる水の
  潜熱は考慮していない。
- 既定値 `kappa_air = 1.68d-2`、`kappa_n = 1.4`、`cp_air = 850`(300 K 付近の CO2)は文献未確認。
