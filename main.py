"""Консольный запуск расчёта и сравнения с HYSYS.

Важно: текущая термодинамическая реализация является исследовательским прототипом.
Она не эквивалентна коммерческой CPA/CSMGem и требует верификации параметров.
"""
from __future__ import annotations
import json, sqlite3, sys, traceback
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from cpa_csm.optimizer import predict_hydrate_temperature, optimize_methanol

ROOT = Path(__file__).resolve().parent
DB_DEFAULT = ROOT / 'data' / 'my_database.db'
OUT = ROOT / 'results'
SUPPORTED = {'N2':'n2','CO2':'co2','C1':'ch4','C2':'c2h6','C3':'c3h8',
             'n2':'n2','co2':'co2','ch4':'ch4','c1':'ch4','c2':'c2h6','c3':'c3h8'}
MW_NAMES = {'n2':'N2','co2':'CO2','ch4':'C1','c2h6':'C2','c3h8':'C3'}
COLORS = ['#2878d0','#ff6b2c','#00b894','#f0a000']


def ask_float(prompt, default, low=None, high=None):
    while True:
        raw=input(f'{prompt} [{default}]: ').strip()
        try: v=float(raw) if raw else float(default)
        except ValueError: print('Введите число.'); continue
        if low is not None and v < low: print(f'Значение должно быть не меньше {low}.'); continue
        if high is not None and v > high: print(f'Значение должно быть не больше {high}.'); continue
        return v


def load_config():
    cfg=json.loads((ROOT/'config.json').read_text(encoding='utf-8'))
    return cfg


def available_scenarios(db):
    with sqlite3.connect(str(db)) as con:
        rows=con.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()
    ids=sorted(int(n[0].split('_')[1]) for n in rows if n[0].startswith('Composition_') and n[0].split('_')[-1].isdigit())
    return ids


def load_hysys_scenario(db, sid):
    with sqlite3.connect(str(db)) as con:
        df=pd.read_sql_query(f'SELECT * FROM "Composition_{sid}"',con)
        mol=pd.read_sql_query(f'SELECT * FROM "Composition_molar{sid}"',con)
    if df.empty or mol.empty: raise ValueError(f'Сценарий {sid}: нет данных HYSYS.')
    m=mol.iloc[0]
    gas={}; omitted={}
    for col in mol.columns:
        if col=='NUMBER_ID' or pd.isna(m[col]) or float(m[col])<=0: continue
        key=SUPPORTED.get(str(col),SUPPORTED.get(str(col).lower()))
        if key: gas[key]=gas.get(key,0.0)+float(m[col])/100.0
        else: omitted[col]=float(m[col])
    if not gas: raise ValueError('Не найдено ни одного поддерживаемого компонента (N2, CO2, C1, C2, C3).')
    total=sum(gas.values()); gas={k:v/total for k,v in gas.items()}
    df['P_MPa']=pd.to_numeric(df['Pressure'],errors='coerce')
    df['T_hysys_C']=pd.to_numeric(df['GIDRAT_Temperature'],errors='coerce')
    df=df.dropna(subset=['P_MPa','T_hysys_C'])
    df=df[(df.P_MPa>0)&(df.P_MPa<100)]
    if df.empty: raise ValueError('В сценарии нет корректных Pressure/GIDRAT_Temperature.')
    # Историческая база: единицы MPa и °C пока являются предположением.
    return gas,df,omitted


def load_hysys_csv(csv_dir, sid):
    folder=Path(csv_dir)
    comp_file=folder/f'Composition_{sid}.csv'
    mol_file=folder/f'Composition_molar{sid}.csv'
    if not comp_file.exists() or not mol_file.exists():
        raise FileNotFoundError(f'Не найдены оба файла сценария: {comp_file.name} и {mol_file.name}')
    df=pd.read_csv(comp_file,encoding='utf-8-sig')
    mol=pd.read_csv(mol_file,encoding='utf-8-sig')
    if df.empty or mol.empty: raise ValueError(f'Сценарий {sid}: CSV пустой.')
    m=mol.iloc[0]; gas={}; omitted={}
    for col in mol.columns:
        if col=='NUMBER_ID' or pd.isna(m[col]) or float(m[col])<=0: continue
        key=SUPPORTED.get(str(col),SUPPORTED.get(str(col).lower()))
        if key: gas[key]=gas.get(key,0.0)+float(m[col])/100.0
        else: omitted[col]=float(m[col])
    if not gas: raise ValueError('Не найдены поддерживаемые компоненты газа.')
    total=sum(gas.values()); gas={k:v/total for k,v in gas.items()}
    df['P_MPa']=pd.to_numeric(df['Pressure'],errors='coerce')
    df['T_hysys_C']=pd.to_numeric(df['GIDRAT_Temperature'],errors='coerce')
    df=df.dropna(subset=['P_MPa','T_hysys_C'])
    df=df[(df.P_MPa>0)&(df.P_MPa<100)]
    if df.empty: raise ValueError('В CSV нет корректных Pressure/GIDRAT_Temperature.')
    return gas,df,omitted


def manual_gas():
    names={'ch4':'Метан CH4','c2h6':'Этан C2H6','c3h8':'Пропан C3H8','co2':'Диоксид углерода CO2','n2':'Азот N2'}
    print('\nВведите молярный состав газа в процентах. Неиспользуемому компоненту задайте 0.')
    gas={k:ask_float(f'{v}, %',0,0,100) for k,v in names.items()}
    s=sum(gas.values())
    if abs(s-100)>0.01: raise ValueError(f'Сумма состава равна {s:.3f}%, а должна быть 100%.')
    return {k:v/100 for k,v in gas.items() if v>0}


def model_curves(gas, pressures_mpa, cfg, temps_c, methanol_levels):
    rows=[]; tmin=temps_c[0]+273.15; tmax=temps_c[1]+273.15
    kij=cfg.get('binary_kij',{})
    for w in methanol_levels:
        for p in pressures_mpa:
            t=predict_hydrate_temperature(tmin,tmax,(tmin+tmax)/2,float(p)*1e6,gas,
                cfg['components'],kij,cfg['hydrate'],float(w))
            rows.append({'methanol_wt_pct':w,'pressure_MPa':float(p),
                         'temperature_C':float(t-273.15) if np.isfinite(t) else np.nan})
    return pd.DataFrame(rows)


def draw_plot(hysys, curves, scenario_label):
    fig,ax=plt.subplots(figsize=(12,7))
    for i,w in enumerate(sorted(curves.methanol_wt_pct.unique())):
        part=curves[curves.methanol_wt_pct==w].dropna().sort_values('temperature_C')
        if not part.empty:
            ax.plot(part.temperature_C,part.pressure_MPa, color=COLORS[i%len(COLORS)],lw=2.5,
                    label=f'Расчёт CPA + CSM, MeOH {w:g} мас.%')
    if hysys is not None and not hysys.empty:
        ref=hysys.groupby('P_MPa',as_index=False).T_hysys_C.mean().sort_values('T_hysys_C')
        ax.plot(ref.T_hysys_C,ref.P_MPa,color='#202020',lw=2.5,label='Эталон HYSYS')
    ax.set_title(f'Кривые гидратообразования — {scenario_label}')
    ax.set_xlabel('Температура, °C'); ax.set_ylabel('Давление, MPa')
    ax.grid(True,alpha=.3); ax.legend(); fig.tight_layout()
    OUT.mkdir(exist_ok=True)
    path=OUT/'hydrate_curves.png'; fig.savefig(path,dpi=180); plt.close(fig)
    return path


def main():
    print('='*66+'\n CPA_CSMGem — расчёт и сравнение с HYSYS\n'+'='*66)
    print('ВНИМАНИЕ: исследовательский прототип. Результаты не являются\n'
          'проверенной промышленной рекомендацией по дозировке метанола.\n')
    cfg=load_config()
    print('Источник состава газа:')
    print('  1 — выбрать сценарий из встроенной базы HYSYS (SQLite)')
    print('  2 — загрузить пару CSV из HYSYS (Composition_N + Composition_molarN)')
    print('  3 — ввести состав газа вручную')
    mode=input('Ваш выбор [1]: ').strip() or '1'
    hysys=None; omitted={}; label='Ручной состав'
    if mode=='1':
        db=DB_DEFAULT
        if not db.exists():
            raw=input('Путь к my_database.db: ').strip().strip('"')
            db=Path(raw)
        ids=available_scenarios(db)
        print(f'Найдено сценариев: {len(ids)}')
        sid=int(ask_float(f'Номер сценария {ids[0]}–{ids[-1]}',1,1))
        gas,hysys,omitted=load_hysys_scenario(db,sid); label=f'HYSYS Composition_{sid}'
        print('Состав газа (мол. доли):',', '.join(f'{k}={v:.5f}' for k,v in gas.items()))
        if omitted:
            print('ПРЕДУПРЕЖДЕНИЕ: компоненты не поддерживаются текущей моделью и исключены:',
                  ', '.join(f'{k}={v:.3f}%' for k,v in omitted.items()))
            print('Состав поддерживаемых компонентов перенормирован до 100%.')
    elif mode=='2':
        folder=Path(input(f'Папка с CSV [{ROOT / "data" / "CSV_export"}]: ').strip().strip('\"') or (ROOT/'data'/'CSV_export'))
        sid=int(ask_float('Номер сценария',1,1))
        gas,hysys,omitted=load_hysys_csv(folder,sid); label=f'HYSYS CSV Composition_{sid}'
        print('Состав газа (мол. доли):',', '.join(f'{k}={v:.5f}' for k,v in gas.items()))
        if omitted: print('ПРЕДУПРЕЖДЕНИЕ: исключены неподдерживаемые компоненты:', ', '.join(f'{k}={v:.3f}%' for k,v in omitted.items()))
    elif mode=='3': gas=manual_gas()
    else: raise ValueError('Нужно выбрать 1, 2 или 3.')

    print('\nДиапазон температур, в котором ищется равновесие:')
    tlo=ask_float('Минимальная температура, °C',-50,-100,100)
    thi=ask_float('Максимальная температура, °C',40,-99,150)
    if thi<=tlo: raise ValueError('Максимальная температура должна быть выше минимальной.')
    levels_raw=input('Концентрации метанола через запятую, мас.% [0,10,20,30]: ').strip() or '0,10,20,30'
    levels=[float(x.strip()) for x in levels_raw.split(',')]
    if any(x<0 or x>=100 for x in levels): raise ValueError('Концентрации должны быть от 0 до 100%.')

    if hysys is not None:
        pmin=float(hysys.P_MPa.min()); pmax=float(hysys.P_MPa.max())
        print(f'Диапазон давления HYSYS: {pmin:.3f}–{pmax:.3f} MPa')
        n=int(ask_float('Количество точек расчётной кривой',35,5,200))
        pressures=np.linspace(pmin,pmax,n)
    else:
        pmin=ask_float('Минимальное давление, MPa',1,0.01,1000)
        pmax=ask_float('Максимальное давление, MPa',20,pmin,1000)
        n=int(ask_float('Количество точек кривой',35,5,200))
        pressures=np.linspace(pmin,pmax,n)

    print('\nВыполняется расчёт кривых...')
    curves=model_curves(gas,pressures,cfg,(tlo,thi),levels)
    if curves.temperature_C.notna().sum()==0:
        raise RuntimeError('Модель не нашла равновесные корни в заданном диапазоне температур. Измените диапазон или проверьте параметры.')
    OUT.mkdir(exist_ok=True)
    curves.to_csv(OUT/'calculated_curves.csv',index=False,encoding='utf-8-sig')
    if hysys is not None:
        hysys[['P_MPa','T_hysys_C']].to_csv(OUT/'hysys_reference_curve.csv',index=False,encoding='utf-8-sig')
        # Сравниваем только в общем диапазоне давлений и только там, где модель дала корень.
        ref=hysys.groupby('P_MPa',as_index=False).T_hysys_C.mean().sort_values('P_MPa')
        metric_rows=[]
        for w in sorted(curves.methanol_wt_pct.unique()):
            part=curves[curves.methanol_wt_pct==w].dropna().sort_values('pressure_MPa')
            if len(part)<2: continue
            common=ref[(ref.P_MPa>=part.pressure_MPa.min())&(ref.P_MPa<=part.pressure_MPa.max())]
            if common.empty: continue
            pred=np.interp(common.P_MPa.to_numpy(),part.pressure_MPa.to_numpy(),part.temperature_C.to_numpy())
            err=pred-common.T_hysys_C.to_numpy()
            metric_rows.append({'methanol_wt_pct':float(w),'N':int(len(err)),
                'MAE_C':float(np.mean(np.abs(err))),'RMSE_C':float(np.sqrt(np.mean(err**2))),
                'Bias_C':float(np.mean(err))})
        if metric_rows:
            pd.DataFrame(metric_rows).to_csv(OUT/'hysys_comparison_metrics.csv',index=False,encoding='utf-8-sig')
    plot=draw_plot(hysys,curves,label)

    # Оптимизация в контрольной точке: минимальная доза для заданного запаса переохлаждения.
    p_op=float(np.median(pressures)); t_op_c=ask_float('Рабочая температура для подбора дозировки, °C',0,-100,150)
    cfg['optimizer']['required_subcooling_K']=ask_float('Запас по температуре, °C',3,0,30)
    wopt=optimize_methanol(t_op_c+273.15,p_op*1e6,gas,cfg['components'],cfg.get('binary_kij',{}),
                           cfg['hydrate'],cfg['optimizer'],tlo+273.15,thi+273.15)
    print('\n'+'-'*66)
    print('РЕЗУЛЬТАТ')
    print(f'График: {plot.resolve()}')
    print(f'Таблица расчёта: {(OUT/"calculated_curves.csv").resolve()}')
    if np.isfinite(wopt): print(f'Расчётная минимальная массовая доля MeOH: {wopt:.2f}%')
    else: print('Минимальную дозировку определить не удалось в заданных пределах.')
    if hysys is not None:
        print(f'Эталон HYSYS: {(OUT/"hysys_reference_curve.csv").resolve()}')
        if (OUT/'hysys_comparison_metrics.csv').exists(): print(f'Метрики сравнения: {(OUT/"hysys_comparison_metrics.csv").resolve()}')
    print('\nОговорка: кривая HYSYS строится по GIDRAT_Temperature и Pressure. Единицы')
    print('MPa/°C приняты по текущей интерпретации базы и требуют подтверждения.')
    print('Модель использует текущие параметры config.json; они не прошли независимую')
    print('физическую валидацию. CPA в текущем коде — упрощённая SRK/ассоциационная схема.')

if __name__=='__main__':
    try: main()
    except KeyboardInterrupt: print('\nОстановлено пользователем.')
    except Exception as exc:
        print(f'\nОШИБКА: {exc}')
        traceback.print_exc()
        input('\nНажмите Enter для выхода...')
        sys.exit(1)
    input('\nГотово. Нажмите Enter для выхода...')
