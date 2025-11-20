"""
Cell Viability Dose-Response Analysis Web App

Streamlit 기반 웹 대시보드로 약물 독성 분석을 수행합니다.
- Excel 파일 업로드 및 파싱
- 데이터 정규화 (CON 기준)
- 4-Parameter Logistic (4PL) 곡선 피팅
- IC50 및 R² 계산
- 인터랙티브 시각화 및 예측
"""

import streamlit as st
import pandas as pd
import numpy as np
import re
from scipy.optimize import curve_fit
from scipy.interpolate import make_interp_spline
from sklearn.metrics import r2_score
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from typing import Dict, List, Tuple, Optional
import io


# ============================================================================
# 유틸리티 함수
# ============================================================================

def parse_filename(filename: str) -> Dict[str, str]:
    """
    파일명에서 Cell Type과 Drug Name을 추출합니다.
    
    파일명 형식: (6과제-신장)신장생체조직칩_CCK8_HGMVEC_Cisplatin_251027.xlsx
    - CCK8_ 다음 단어가 Cell Type (예: HGMVEC)
    - 그 다음 단어가 Drug Name (예: Cisplatin)
    """
    # 파일 확장자 제거
    name = filename.replace('.xlsx', '').replace('.xls', '')
    
    # CCK8_ 키워드 찾기
    if 'CCK8_' in name:
        # CCK8_ 이후 부분 추출
        after_cck8 = name.split('CCK8_', 1)[1]
        parts = after_cck8.split('_')
        
        cell_type = parts[0] if len(parts) > 0 else "Unknown"
        drug_name = parts[1] if len(parts) > 1 else "Unknown"
    else:
        # 기존 로직 (fallback)
        parts = name.split('_')
        cell_type = parts[0] if len(parts) > 0 else "Unknown"
        drug_name = parts[1] if len(parts) > 1 else "Unknown"
    
    return {
        "cell_type": cell_type,
        "drug_name": drug_name,
        "full_name": name
    }


def get_drug_profile(drug_name: str) -> Dict:
    """
    약물 이름에 따라 프로파일을 반환합니다.
    
    Returns:
    --------
    {
        "vehicle": str,  # Vehicle 레이블 (예: "PBS 1%", "DMSO 1%", None)
        "concentrations": List[str],  # 농도 레이블 리스트
        "unit": str,  # 단위 ("uM" 또는 "mg/mL")
        "max_conc": float,  # 최대 농도 (외삽 범위 결정용)
    }
    """
    drug_upper = drug_name.upper()
    
    if "TACROLIMUS" in drug_upper:
        return {
            "vehicle": "DMSO 1%",
            "concentrations": ["DMSO 1%", "30 uM", "60 uM", "90 uM"],
            "unit": "uM",
            "max_conc": 90.0,
        }
    elif "GENTAMICIN" in drug_upper:
        return {
            "vehicle": "CON",  # Vehicle = CON (0 또는 CON)
            "concentrations": ["CON", "0.05 mg/mL", "0.5 mg/mL", "5 mg/mL"],  # CON 포함
            "unit": "mg/mL",
            "max_conc": 5.0,
        }
    elif "CISPLATIN" in drug_upper:
        return {
            "vehicle": "PBS 1%",
            "concentrations": ["PBS 1%", "30 uM", "60 uM", "90 uM"],
            "unit": "uM",
            "max_conc": 90.0,
        }
    else:
        # 기본값 (Cisplatin과 동일)
        return {
            "vehicle": "PBS 1%",
            "concentrations": ["PBS 1%", "30 uM", "60 uM", "90 uM"],
            "unit": "uM",
            "max_conc": 90.0,
        }


def clean_label(label: str, drug_profile: Optional[Dict] = None) -> str:
    """
    Concentration Label을 표준화합니다.
    
    Parameters:
    -----------
    label : str
        원본 레이블
    drug_profile : Dict, optional
        약물 프로파일 (get_drug_profile로 얻은 딕셔너리)
    
    Returns:
    --------
    str
        표준화된 레이블
    """
    label_str = str(label).strip()
    label_upper = label_str.upper().replace(' ', '')  # 공백 제거 후 대문자
    
    # 1. CON 처리 (PBS, DMSO와 구분)
    if 'CON' in label_upper and 'PBS' not in label_upper and 'DMSO' not in label_upper:
        return "CON"
    
    # 2. DMSO 처리 (다양한 형식 지원)
    if 'DMSO' in label_upper:
        # DMSO 1%, DMSO1%, DMSO 등 모두 처리
        if '1%' in label_upper or '1' in label_upper:
            return "DMSO 1%"
        return "DMSO 1%"  # 기본값
    
    # 3. PBS 처리
    if 'PBS' in label_upper:
        # PBS 1%, PBS1%, PBS 등 모두 처리
        if '1%' in label_upper or '1' in label_upper:
            return "PBS 1%"
        return "PBS 1%"  # 기본값
    
    # 4. mg/mL 단위 처리 (강화된 정규표현식)
    # mg/mL, mg/ml, MG/ML, mgmL 등 다양한 형식 지원
    mgml_pattern = re.search(r'([\d.]+)\s*(?:mg|MG)\s*[/]?\s*(?:ml|mL|ML)', label_str, re.IGNORECASE)
    if mgml_pattern:
        number = float(mgml_pattern.group(1))
        # 소수점 처리 (0.05, 0.5, 5.0 등)
        if abs(number - int(number)) < 1e-6:
            return f"{int(number)} mg/mL"
        else:
            # 소수점 자릿수 유지 (0.05, 0.5 등)
            return f"{number} mg/mL"
    
    # 5. uM 단위 처리 (강화된 정규표현식)
    # uM, μM, µM, UM 등 다양한 형식 지원
    um_pattern = re.search(r'([\d.]+)\s*(?:u|μ|µ|U)\s*M', label_str, re.IGNORECASE)
    if um_pattern:
        number = float(um_pattern.group(1))
        # 정수로 변환 (30.0 -> 30)
        if abs(number - int(number)) < 1e-6:
            number = int(number)
        return f"{number} uM"
    
    # 6. 숫자만 있는 경우 (단위 없음) - 약물 프로파일에 따라 추론
    number_only = re.search(r'^([\d.]+)$', label_str)
    if number_only:
        number = float(number_only.group(1))
        if drug_profile:
            unit = drug_profile.get('unit', 'uM')
            if unit == 'mg/mL':
                if abs(number - int(number)) < 1e-6:
                    return f"{int(number)} mg/mL"
                return f"{number} mg/mL"
            else:
                if abs(number - int(number)) < 1e-6:
                    return f"{int(number)} uM"
                return f"{number} uM"
        else:
            # 기본값: uM
            if abs(number - int(number)) < 1e-6:
                return f"{int(number)} uM"
            return f"{number} uM"
    
    # 매칭되지 않으면 원본 반환
    return label_str


def extract_concentration_from_row_label(label: str) -> float:
    """
    행 레이블에서 농도를 추출합니다.
    - 'CON' 또는 'PBS 1%' -> 0 (또는 1e-9 for log scale)
    - '30 uM' -> 30
    - '60 uM' -> 60
    - '90 uM' -> 90
    """
    label = str(label).strip().upper()
    
    if 'CON' in label or 'PBS' in label:
        return 0.0  # 실제로는 1e-9로 변환될 수 있음
    
    # 숫자 추출 (uM, μM, µM 등 처리)
    match = re.search(r'([\d.]+)\s*[Uµ]?M', label, re.IGNORECASE)
    if match:
        return float(match.group(1))
    
    return np.nan


def normalize_data(df: pd.DataFrame, con_mean: float) -> pd.DataFrame:
    """
    CON 평균을 기준으로 데이터를 정규화합니다.
    
    Normalized % = (Raw Value / Mean_CON) × 100
    """
    df_normalized = df.copy()
    
    # 숫자형 컬럼만 정규화
    numeric_cols = df.select_dtypes(include=[np.number]).columns
    
    for col in numeric_cols:
        if con_mean > 0:
            df_normalized[col] = (df[col] / con_mean) * 100
        else:
            df_normalized[col] = np.nan
    
    return df_normalized


# ============================================================================
# 4-Parameter Logistic (4PL) 모델
# ============================================================================

def four_parameter_logistic(x, bottom, top, ic50, hill_slope):
    """
    4-Parameter Logistic (Hill Equation) 모델
    
    Parameters:
    -----------
    x : 농도
    bottom : 최소값 (하한선)
    top : 최대값 (상한선)
    ic50 : 50% 효과 농도
    hill_slope : Hill 계수 (경사)
    """
    return bottom + (top - bottom) / (1 + (x / ic50) ** hill_slope)


def fit_4pl_model(concentrations: np.ndarray, viabilities: np.ndarray, 
                  include_zero: bool = True, fix_top_100: bool = False) -> Tuple[Optional[Dict], Optional[str]]:
    """
    4PL 모델을 피팅하고 IC50 및 R²를 계산합니다.
    
    Returns:
    --------
    (params_dict, error_message)
    params_dict: {"bottom", "top", "ic50", "hill_slope", "r2"} 또는 None
    error_message: 오류 메시지 또는 None
    """
    # 유효한 데이터만 필터링
    valid_mask = ~(np.isnan(concentrations) | np.isnan(viabilities))
    x = concentrations[valid_mask]
    y = viabilities[valid_mask]
    
    if len(x) < 4:
        return None, "최소 4개의 데이터 포인트가 필요합니다."
    
    # Zero point 처리
    if not include_zero:
        non_zero_mask = x > 0
        x = x[non_zero_mask]
        y = y[non_zero_mask]
        if len(x) < 4:
            return None, "Zero point 제외 시 최소 4개의 데이터 포인트가 필요합니다."
    
    # Log scale을 위한 최소값 처리 (0을 작은 값으로 변환)
    x_fit = x.copy()
    if np.any(x_fit == 0):
        x_fit[x_fit == 0] = 1e-9
    
    # 초기 파라미터 추정
    y_min = np.min(y)
    y_max = np.max(y)
    y_range = y_max - y_min
    
    # IC50 초기값: 중간 농도
    x_sorted = np.sort(x_fit[x_fit > 0])
    ic50_init = x_sorted[len(x_sorted) // 2] if len(x_sorted) > 0 else np.median(x_fit[x_fit > 0])
    
    # Hill slope 초기값
    hill_init = 1.0
    
    # Top 값 설정 (fix_top_100 옵션에 따라)
    if fix_top_100:
        top_init = 100.0
        top_lower = 99.999
        top_upper = 100.001
    else:
        top_init = min(100, y_max + 0.1 * y_range)
        top_lower = 0
        top_upper = 200
    
    initial_params = [
        max(0, y_min - 0.1 * y_range),  # bottom
        top_init,  # top
        ic50_init,  # ic50
        hill_init  # hill_slope
    ]
    
    # 파라미터 경계
    bounds = (
        [0, top_lower, 1e-10, 0.1],  # lower bounds
        [200, top_upper, 1e6, 10]  # upper bounds
    )
    
    try:
        # 곡선 피팅
        popt, _ = curve_fit(
            four_parameter_logistic,
            x_fit,
            y,
            p0=initial_params,
            bounds=bounds,
            maxfev=10000
        )
        
        bottom, top, ic50, hill_slope = popt
        
        # 예측값 계산
        y_pred = four_parameter_logistic(x_fit, *popt)
        
        # R² 계산
        r2 = r2_score(y, y_pred)
        
        return {
            "bottom": bottom,
            "top": top,
            "ic50": ic50,
            "hill_slope": hill_slope,
            "r2": r2
        }, None
        
    except Exception as e:
        return None, f"곡선 피팅 실패: {str(e)}"


# ============================================================================
# 데이터 로딩 및 처리
# ============================================================================

def load_excel_data(uploaded_file) -> Tuple[Optional[pd.DataFrame], Optional[str]]:
    """
    업로드된 Excel 파일에서 "분당A" 시트의 C3:G48 범위를 로드합니다.
    
    - Row 3: Headers
    - Rows 4-48: Data
    - Column C: Experiment Count
    - Column D: Replicate ID
    - Column E: Concentration Label
    - Column F: Raw Viability
    - Column G: Pre-normalized (ignored)
    
    Returns:
    --------
    (DataFrame, error_message)
    - DataFrame: 로드된 데이터 또는 None
    - error_message: 오류 메시지 또는 None
    """
    try:
        # Excel 파일 열기
        xls = pd.ExcelFile(uploaded_file, engine='openpyxl')
        
        # "분당A" 시트 확인
        if '분당A' not in xls.sheet_names:
            available_sheets = ', '.join(xls.sheet_names)
            error_msg = (
                f"⚠️ **시트 '분당A'를 찾을 수 없습니다.**\n\n"
                f"파일 '{uploaded_file.name}'에 '분당A' 시트가 없습니다.\n\n"
                f"**사용 가능한 시트:** {available_sheets}\n\n"
                f"파일을 확인하고 '분당A' 시트가 있는지 확인해주세요."
            )
            return None, error_msg
        
        # C3:G48 범위 읽기
        # Row 3가 헤더이므로 skiprows=2 (0-indexed)
        # Rows 4-48이 데이터이므로 nrows=45 (48-4+1=45, 하지만 헤더 포함하면 46)
        # 실제로는 skiprows=2로 Row 3를 헤더로, 나머지 45행을 읽음
        try:
            df = pd.read_excel(
                xls, 
                sheet_name='분당A',
                usecols="C:G",
                skiprows=2,  # Row 3를 헤더로 (0-indexed: 2)
                nrows=45,    # Rows 4-48 (45 rows)
                engine='openpyxl'
            )
        except Exception as e:
            # 범위 읽기 실패 시 전체 시트를 읽고 수동으로 필터링
            df_full = pd.read_excel(xls, sheet_name='분당A', engine='openpyxl')
            # C3:G48 범위 추출 (0-indexed: C=2, G=6, Row 3=2, Row 48=47)
            if df_full.shape[0] < 48 or df_full.shape[1] < 7:
                return None, f"파일의 데이터 범위가 부족합니다. 최소 48행, 7컬럼이 필요합니다."
            df = df_full.iloc[2:48, 2:7].copy()  # Rows 3-48 (2:48), Columns C-G (2:7)
            # 헤더 설정
            df.columns = df.iloc[0]
            df = df.iloc[1:].reset_index(drop=True)
        
        # 컬럼 이름 설정
        expected_columns = ['Experiment_Count', 'Replicate_ID', 'Concentration_Label', 'Raw_Viability', 'Pre_normalized']
        if len(df.columns) >= 5:
            df.columns = expected_columns[:len(df.columns)]
        else:
            return None, f"예상된 컬럼 수(5개)와 다릅니다. 실제 컬럼 수: {len(df.columns)}"
        
        # 빈 행 제거
        df = df.dropna(how='all')
        
        # 데이터가 있는지 확인
        if df.empty:
            return None, "C3:G48 범위에 유효한 데이터가 없습니다."
        
        # Concentration_Label과 Raw_Viability가 있는지 확인
        if 'Concentration_Label' not in df.columns or 'Raw_Viability' not in df.columns:
            return None, f"필수 컬럼이 없습니다. 컬럼: {list(df.columns)}"
        
        # Raw_Viability를 숫자로 변환
        df['Raw_Viability'] = pd.to_numeric(df['Raw_Viability'], errors='coerce')
        
        # 유효한 데이터만 필터링
        df = df.dropna(subset=['Concentration_Label', 'Raw_Viability'])
        
        # Concentration_Label을 문자열로 변환하고 공백 제거
        df['Concentration_Label'] = df['Concentration_Label'].astype(str).str.strip()
        
        if df.empty:
            return None, "유효한 Concentration_Label과 Raw_Viability 데이터가 없습니다."
        
        # Column G (Pre_normalized) 완전히 제거 - 사용하지 않음
        if 'Pre_normalized' in df.columns:
            df = df.drop(columns=['Pre_normalized'])
        
        # 필수 컬럼만 유지: Concentration_Label, Raw_Viability
        df = df[['Concentration_Label', 'Raw_Viability']].copy()
        
        return df, None
    
    except Exception as e:
        # 더 자세한 오류 정보 제공
        error_details = str(e)
        error_msg = (
            f"⚠️ **파일 로드 오류:**\n\n"
            f"오류 내용: {error_details}\n\n"
            f"**가능한 원인:**\n"
            f"1. Excel 파일이 손상되었거나 읽을 수 없습니다.\n"
            f"2. '분당A' 시트의 C3:G48 범위에 데이터가 없습니다.\n"
            f"3. openpyxl 엔진이 설치되지 않았을 수 있습니다.\n\n"
            f"**해결 방법:**\n"
            f"- Excel 파일을 열어서 '분당A' 시트의 C3:G48 범위를 확인하세요.\n"
            f"- Row 3에 헤더가 있고, Rows 4-48에 데이터가 있는지 확인하세요.\n"
            f"- `pip install openpyxl` 명령으로 openpyxl을 설치하세요."
        )
        return None, error_msg


def process_uploaded_file(uploaded_file) -> Optional[Dict]:
    """
    업로드된 파일을 처리하고 정규화된 데이터를 반환합니다.
    
    Returns:
    --------
    {
        "filename": str,
        "cell_type": str,
        "drug_name": str,
        "raw_data": pd.DataFrame,
        "normalized_data": pd.DataFrame,
        "summary": pd.DataFrame,  # Concentration | Mean % | SD
        "con_mean": float
    }
    """
    # 파일명 파싱
    file_info = parse_filename(uploaded_file.name)
    
    # 데이터 로드
    df_raw, error_msg = load_excel_data(uploaded_file)
    if df_raw is None:
        if error_msg:
            st.error(error_msg)
        return None
    
    # 약물 프로파일 가져오기
    drug_profile = get_drug_profile(file_info['drug_name'])
    
    # 레이블 표준화 - 데이터 로드 직후 즉시 적용 (약물 프로파일 사용)
    df_raw['Concentration_Label'] = df_raw['Concentration_Label'].apply(
        lambda x: clean_label(x, drug_profile)
    )
    
    # CON 행 찾기 (표준화된 Concentration_Label 컬럼에서)
    con_mask = df_raw['Concentration_Label'] == 'CON'
    con_rows = df_raw[con_mask]
    
    if len(con_rows) == 0:
        # 디버깅 정보
        unique_labels = df_raw['Concentration_Label'].unique()[:20]
        labels_str = '\n'.join([f"  - '{label}'" for label in unique_labels])
        
        debug_info = (
            f"\n\n**파일 구조 정보:**\n"
            f"- 총 행 수: {len(df_raw)}\n"
            f"- 발견된 Concentration_Label 샘플 (처음 20개):\n{labels_str}\n\n"
            f"**해결 방법:**\n"
            f"1. Excel 파일의 '분당A' 시트에서 Column E를 확인하세요.\n"
            f"2. 'CON' 레이블이 정확히 입력되어 있는지 확인하세요.\n"
            f"3. 공백이나 특수문자가 없는지 확인하세요."
        )
        
        st.error(
            f"⚠️ **'{uploaded_file.name}': CON 행을 찾을 수 없습니다.**{debug_info}"
        )
        return None
    
    # CON 평균 계산 (Raw_Viability 값들의 평균) - 엄격한 재계산
    con_values = con_rows['Raw_Viability'].values
    con_values = con_values[~np.isnan(con_values)]
    
    if len(con_values) == 0:
        st.warning(f"'{uploaded_file.name}': CON 데이터에 유효한 Raw_Viability 값이 없습니다.")
        return None
    
    # CON의 Raw_Viability 평균 계산
    current_con_mean = np.mean(con_values)
    
    if current_con_mean == 0:
        st.warning(f"'{uploaded_file.name}': CON 평균이 0입니다. 정규화할 수 없습니다.")
        return None
    
    # 정규화된 데이터 생성 - 엄격한 재계산
    # Column G (Pre_normalized)는 완전히 무시하고 Raw_Viability만 사용
    df_normalized = df_raw[['Concentration_Label', 'Raw_Viability']].copy()
    
    # 새로운 Calculated_Norm_Viability 컬럼 생성
    # 공식: (Raw_Viability / current_con_mean) * 100
    df_normalized['Calculated_Norm_Viability'] = (df_normalized['Raw_Viability'] / current_con_mean) * 100
    
    # 검증: CON의 Calculated_Norm_Viability 평균이 반드시 100.00이어야 함
    con_normalized = df_normalized[df_normalized['Concentration_Label'] == 'CON']['Calculated_Norm_Viability'].values
    con_normalized_mean = np.mean(con_normalized[~np.isnan(con_normalized)])
    
    # 반올림 오차 허용 (0.01% 이내)
    if abs(con_normalized_mean - 100.0) > 0.01:
        st.warning(f"⚠️ 정규화 검증 실패: CON 평균이 {con_normalized_mean:.2f}%입니다. (예상: 100.00%)")
    
    # 호환성을 위해 Normalized_Viability도 동일한 값으로 설정
    df_normalized['Normalized_Viability'] = df_normalized['Calculated_Norm_Viability'].copy()
    
    # 약물 프로파일 가져오기
    drug_profile = get_drug_profile(file_info['drug_name'])
    
    # Concentration Label을 숫자로 변환 (내부 사용용, 필터링은 하지 않음)
    def parse_concentration(label, profile=drug_profile):
        """
        Concentration Label을 숫자로 변환하는 강력한 파싱 함수
        - 'CON', 'PBS 1%', 'DMSO 1%' -> 0
        - '30 uM' -> 30.0
        - '0.05 mg/mL' -> 0.05
        """
        label_str = str(label).strip()
        label_upper = label_str.upper().replace(' ', '')
        
        # 1. CON, PBS, DMSO 처리
        if 'CON' in label_upper or 'PBS' in label_upper or 'DMSO' in label_upper:
            return 0.0
        
        # 2. mg/mL 단위 처리 (강화된 정규표현식)
        mgml_match = re.search(r'([\d.]+)\s*(?:mg|MG)\s*[/]?\s*(?:ml|mL|ML)', label_str, re.IGNORECASE)
        if mgml_match:
            return float(mgml_match.group(1))
        
        # 3. uM 단위 처리 (강화된 정규표현식)
        um_match = re.search(r'([\d.]+)\s*(?:u|μ|µ|U)\s*M', label_str, re.IGNORECASE)
        if um_match:
            return float(um_match.group(1))
        
        # 4. 숫자만 있는 경우
        number_match = re.search(r'^([\d.]+)$', label_str)
        if number_match:
            return float(number_match.group(1))
        
        return np.nan
    
    # Concentration_uM 컬럼 생성 (내부 사용용, 필터링은 하지 않음)
    df_normalized['Concentration_uM'] = df_normalized['Concentration_Label'].apply(
        lambda x: parse_concentration(x, drug_profile)
    )
    
    # 요약 테이블 생성 - Concentration_Label로 직접 그룹화 (모든 행 유지)
    # 숫자 변환 없이 문자열 레이블 그대로 사용
    summary_rows = []
    
    # Concentration_Label로 그룹화
    for label, group in df_normalized.groupby('Concentration_Label'):
        label_str = str(label).strip()
        
        # Calculated_Norm_Viability 사용
        viability_values = group['Calculated_Norm_Viability'].values
        viability_values = viability_values[~np.isnan(viability_values)]
        
        if len(viability_values) > 0:
            mean_val = np.mean(viability_values)
            std_val = np.std(viability_values) if len(viability_values) > 1 else 0
            count = len(viability_values)
            
            # CV(%) 계산: CV = (SD / Mean) * 100
            cv_val = (std_val / mean_val * 100) if mean_val != 0 else 0
            
            # CON인 경우 평균이 반드시 100.00이 되도록 강제
            if 'CON' in label_str.upper():
                mean_val = 100.00  # 수학적으로 항상 100이어야 하므로 강제 설정
            
            summary_rows.append({
                "농도": label_str,
                "평균": round(mean_val, 2),
                "SD": round(std_val, 2),
                "CV(%)": round(cv_val, 2),
                "Count": count
            })
    
    df_summary = pd.DataFrame(summary_rows)
    # 문자열 레이블 그대로 유지 (숫자 정렬 안 함)
    
    return {
        "filename": uploaded_file.name,
        "cell_type": file_info["cell_type"],
        "drug_name": file_info["drug_name"],
        "drug_profile": drug_profile,  # 약물 프로파일 추가
        "raw_data": df_raw,
        "normalized_data": df_normalized,
        "summary": df_summary,
        "con_mean": current_con_mean
    }


# ============================================================================
# 시각화 함수
# ============================================================================

def create_dose_response_plot(
    summary_df: pd.DataFrame,
    fit_params: Optional[Dict],
    normalized_data: Optional[pd.DataFrame] = None,
    include_zero: bool = True,
    show_ci: bool = True,
    title: str = "Dose-Response Curve",
    x_plot_coords: Optional[np.ndarray] = None,
    concentration_labels: Optional[List[str]] = None,
    drug_profile: Optional[Dict] = None
) -> go.Figure:
    """
    용량-반응 곡선을 Plotly로 생성합니다.
    고정된 카테고리 순서와 스플라인 보간 곡선을 사용합니다.
    """
    fig = go.Figure()
    
    # summary_df에서 컬럼 확인
    if "평균" in summary_df.columns:
        mean_col = "평균"
        sd_col = "SD"
        label_col = "농도"
    elif "mean" in summary_df.columns:
        mean_col = "mean"
        sd_col = "std"
        label_col = "농도" if "농도" in summary_df.columns else None
    else:
        raise ValueError("Mean 컬럼을 찾을 수 없습니다. summary_df에 '평균' 또는 'mean' 컬럼이 필요합니다.")
    
    # 약물 프로파일에 따른 카테고리 순서 정의
    if drug_profile:
        target_order = drug_profile['concentrations']
    else:
        # 기본값 (Cisplatin)
        target_order = ["PBS 1%", "30 uM", "60 uM", "90 uM"]
    
    # 고정된 순서대로 데이터 추출 (카테고리형 X축: 인덱스 사용)
    x_plot = []  # 카테고리 인덱스 (0, 1, 2, 3...)
    y_plot = []
    error_plot = []
    x_conc_values = []  # 실제 농도 값 (곡선 피팅용, Log Scale)
    
    for i, target_label in enumerate(target_order):
        # summary_df에서 해당 레이블 찾기 (표준화된 레이블이므로 정확히 일치)
        if label_col:
            mask = summary_df[label_col].str.strip() == target_label
            if mask.any():
                row = summary_df[mask].iloc[0]
                
                # 카테고리 인덱스 사용
                x_plot.append(i)
                y_plot.append(row[mean_col])
                error_plot.append(row[sd_col])
                
                # 실제 농도 값 가져오기 (곡선 피팅용, Log Scale)
                conc_value = 0.0
                if normalized_data is not None:
                    matching = normalized_data[normalized_data['Concentration_Label'].str.strip() == target_label]
                    if len(matching) > 0:
                        conc_value = matching['Concentration_uM'].iloc[0]
                        if np.isnan(conc_value):
                            conc_value = 0.0
                
                # Log Scale: 0 농도는 1e-9로 처리
                if conc_value == 0:
                    conc_value = 1e-9
                
                x_conc_values.append(conc_value)
    
    if len(x_plot) == 0:
        # 디버깅 정보
        available_labels = summary_df[label_col].values.tolist() if label_col else []
        raise ValueError(
            f"유효한 데이터 포인트를 찾을 수 없습니다.\n"
            f"찾는 레이블: {target_order}\n"
            f"사용 가능한 레이블: {available_labels}"
        )
    
    x_plot = np.array(x_plot)
    y_plot = np.array(y_plot)
    error_plot = np.array(error_plot)
    x_conc_values = np.array(x_conc_values)
    
    # 마커 플롯 (에러바 포함) - 오렌지 색상
    fig.add_trace(go.Scatter(
        x=x_plot,
        y=y_plot,
        error_y=dict(
            type='data',
            array=error_plot,
            visible=True,
            color='#333333',
            thickness=1.5,
            width=3
        ),
        mode='markers',
        name='Data (Mean ± SD)',
        marker=dict(size=12, color='#ED7D31', line=dict(color='#333333', width=1)),
        hovertemplate='<b>%{text}</b><br>' +
                      '<b>Viability:</b> %{y:.2f}%<br>' +
                      '<extra></extra>',
        text=[target_order[i] for i in x_plot]
    ))
    
    # 스플라인 보간으로 연속 곡선 생성 (카테고리 인덱스 기반)
    if len(x_plot) >= 2:
        # 부드러운 곡선을 위한 더 많은 점 생성 (x_plot.min()부터 x_plot.max()까지)
        x_smooth = np.linspace(x_plot.min(), x_plot.max(), 300)
        
        try:
            # B-spline 보간 (모든 점을 통과)
            # k 값은 데이터 포인트 수에 따라 조정
            k_value = min(3, len(x_plot) - 1)
            if k_value < 1:
                k_value = 1
            
            spline = make_interp_spline(x_plot, y_plot, k=k_value)
            y_smooth = spline(x_smooth)
            
            # 오렌지 색상으로 실선 곡선 그리기 (실험 범위)
            fig.add_trace(go.Scatter(
                x=x_smooth,
                y=y_smooth,
                mode='lines',
                name='Smooth Curve',
                line=dict(color='#ED7D31', width=3),
                hovertemplate='<b>Viability:</b> %{y:.2f}%<br><extra></extra>'
            ))
        except Exception as e:
            # 보간 실패 시 선형 보간 사용
            y_smooth = np.interp(x_smooth, x_plot, y_plot)
            fig.add_trace(go.Scatter(
                x=x_smooth,
                y=y_smooth,
                mode='lines',
                name='Smooth Curve',
                line=dict(color='#ED7D31', width=3),
                hovertemplate='<b>Viability:</b> %{y:.2f}%<br><extra></extra>'
            ))
    
    # 외삽 영역 곡선 추가 (약물별 최대 농도 ~ 150% 범위, Log Scale)
    if fit_params is not None and drug_profile:
        max_conc = drug_profile['max_conc']
        unit = drug_profile['unit']
        
        # 외삽 범위: 최대 농도부터 150%까지 (Log Scale)
        concentrations_extrap = np.logspace(np.log10(max_conc), np.log10(max_conc * 1.5), 200)
        
        y_extrap = four_parameter_logistic(
            concentrations_extrap,
            fit_params["bottom"],
            fit_params["top"],
            fit_params["ic50"],
            fit_params["hill_slope"]
        )
        
        # 카테고리 인덱스로 변환 (외삽 영역)
        max_x_idx = len(target_order) - 1
        extrap_end_x = max_x_idx + 2.0  # 최대 농도의 150% 정도
        x_extrap_idx = np.linspace(float(max_x_idx), extrap_end_x, 200)
        
        # 점선으로 외삽 곡선 그리기
        fig.add_trace(go.Scatter(
            x=x_extrap_idx,
            y=y_extrap,
            mode='lines',
            name='Extrapolation',
            line=dict(color='#ED7D31', width=3, dash='dash'),
            hovertemplate=f'<b>Concentration:</b> %{{customdata:.2e}} {unit}<br>' +
                         '<b>Viability:</b> %{y:.2f}%<br>' +
                         '<extra></extra>',
            customdata=concentrations_extrap
        ))
    
    # 레이아웃 설정 (다크 모드 호환)
    fig.update_layout(
        title=dict(text=title, font=dict(color='white')),
        xaxis_title=dict(text="<b>Treatment Condition</b>", font=dict(color='white')),
        yaxis_title=dict(text="<b>Cell Viability (% of CON)</b>", font=dict(color='white')),
        hovermode='closest',
        height=600,
        plot_bgcolor='rgba(0,0,0,0)',  # 투명 배경
        paper_bgcolor='rgba(0,0,0,0)',  # 투명 배경
        font=dict(color='white'),  # 기본 텍스트 색상
        legend=dict(
            yanchor="top",
            y=0.99,
            xanchor="left",
            x=0.01,
            font=dict(color='white')
        )
    )
    
    # Y축 설정: 0-120, 10 단위 틱 (다크 모드)
    fig.update_yaxes(
        range=[0, 120],
        dtick=10,
        tick0=0,
        showgrid=False,
        linecolor='white',
        linewidth=2,
        tickfont=dict(color='white')
    )
    
    # X축 설정: 카테고리형 (약물 프로파일에 따라 동적 설정)
    if drug_profile:
        max_conc = drug_profile['max_conc']
        unit = drug_profile['unit']
        num_points = len(target_order)
        
        # 외삽 범위 포함 (최대 농도의 150%까지)
        if unit == "mg/mL":
            # Gentamicin: 0.05, 0.5, 5 mg/mL -> 최대 7.5 mg/mL
            extrap_labels = [f"{max_conc * 1.2:.2f} {unit}", f"{max_conc * 1.5:.2f} {unit}"]
        else:
            # uM: 30, 60, 90 uM -> 최대 135 uM
            extrap_labels = [f"{max_conc * 1.2:.0f} {unit}", f"{max_conc * 1.5:.0f} {unit}"]
        
        tickvals = list(range(num_points)) + [num_points, num_points + 1]
        ticktext = target_order + extrap_labels
        
        fig.update_xaxes(
            range=[-0.5, num_points + 1.5],
            tickvals=tickvals,
            ticktext=ticktext,
            showgrid=False,
            linecolor='white',
            linewidth=2,
            tickfont=dict(color='white')
        )
    else:
        # 기본값 (Cisplatin)
        fig.update_xaxes(
            range=[-0.5, 5.5],
            tickvals=[0, 1, 2, 3, 4, 5],
            ticktext=["PBS 1%", "30 uM", "60 uM", "90 uM", "120 uM", "150 uM"],
            showgrid=False,
            linecolor='white',
            linewidth=2,
            tickfont=dict(color='white')
        )
    
    return fig


def create_comparison_plot(
    list_of_data_dicts: List[Dict],
    title: str = "Dose-Response Comparison"
) -> go.Figure:
    """
    여러 데이터셋을 비교하는 그래프를 생성합니다.
    Individual Analysis와 동일한 스타일을 사용하지만 범위는 0-90 uM로 제한됩니다.
    
    Parameters:
    -----------
    list_of_data_dicts : List[Dict]
        각 딕셔너리는 'summary'와 'normalized_data' 키를 포함해야 합니다.
        또한 'cell_type'과 'drug_name' 키도 포함되어야 합니다.
    title : str
        그래프 제목
    
    Returns:
    --------
    go.Figure
        Plotly 그래프 객체
    """
    fig_compare = go.Figure()
    
    # 색상 팔레트
    colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd', '#8c564b']
    
    # 모든 데이터셋의 레이블 수집 (실험 범위만)
    all_labels_set = set()
    for data_dict in list_of_data_dicts:
        if 'drug_profile' in data_dict:
            profile = data_dict['drug_profile']
            all_labels_set.update(profile['concentrations'])
    
    # 각 데이터셋에 대해 마커와 곡선 추가
    for idx, data_dict in enumerate(list_of_data_dicts):
        summary_df_comp = data_dict['summary']
        label = f"{data_dict['cell_type']} - {data_dict['drug_name']}"
        color = colors[idx % len(colors)]
        
        # 약물 프로파일 가져오기
        drug_profile = data_dict.get('drug_profile')
        if drug_profile:
            target_order_comp = drug_profile['concentrations']
        else:
            # 기본값
            target_order_comp = ["PBS 1%", "30 uM", "60 uM", "90 uM"]
        
        # 데이터 추출 (카테고리형 X축: 인덱스 사용)
        df_normalized_comp = data_dict.get('normalized_data')
        x_plot_current = []  # 카테고리 인덱스
        y_plot_current = []
        error_plot_current = []
        x_conc_values_comp = []  # 실제 농도 값 (곡선 피팅용, Log Scale)
        
        for i, target_label in enumerate(target_order_comp):
            mask = summary_df_comp['농도'].str.strip() == target_label
            if mask.any():
                row = summary_df_comp[mask].iloc[0]
                
                # 카테고리 인덱스 사용
                x_plot_current.append(i)
                y_plot_current.append(row['평균'])
                error_plot_current.append(row['SD'])
                
                # 실제 농도 값 가져오기 (곡선 피팅용, Log Scale)
                conc_value = 0.0
                if df_normalized_comp is not None:
                    matching_comp = df_normalized_comp[df_normalized_comp['Concentration_Label'].str.strip() == target_label]
                    if len(matching_comp) > 0:
                        conc_value = matching_comp['Concentration_uM'].iloc[0]
                        if np.isnan(conc_value):
                            conc_value = 0.0
                
                # Log Scale: 0 농도는 1e-9로 처리
                if conc_value == 0:
                    conc_value = 1e-9
                
                x_conc_values_comp.append(conc_value)
        
        if len(x_plot_current) == 0:
            continue
        
        x_plot_current = np.array(x_plot_current)
        y_plot_current = np.array(y_plot_current)
        error_plot_current = np.array(error_plot_current)
        x_conc_values_comp = np.array(x_conc_values_comp)
        
        # 마커 플롯 (에러바 포함) - Individual Analysis와 동일한 스타일
        fig_compare.add_trace(go.Scatter(
            x=x_plot_current,
            y=y_plot_current,
            error_y=dict(
                type='data',
                array=error_plot_current,
                visible=True,
                color='#333333',
                thickness=1.5,
                width=3
            ),
            mode='markers',
            name=label,
            marker=dict(size=12, color=color, line=dict(color='#333333', width=1)),
            hovertemplate=f'<b>{label}</b><br>' +
                         '<b>%{text}</b><br>' +
                         '<b>Viability:</b> %{y:.2f}%<br>' +
                         '<extra></extra>',
            text=[target_order_comp[i] for i in x_plot_current],
            legendgroup=label
        ))
        
        # 4PL 모델 피팅 곡선 그리기 (실험 범위만, 외삽 없음, Log Scale)
        if len(x_conc_values_comp) >= 4:
            # 4PL 모델 피팅 (Log Scale 농도 값 사용)
            fit_params_comp, _ = fit_4pl_model(
                x_conc_values_comp, 
                y_plot_current, 
                include_zero=True, 
                fix_top_100=False
            )
            
            if fit_params_comp:
                # 실험 범위 내에서만 곡선 그리기 (카테고리 인덱스 기반)
                x_curve = np.linspace(x_plot_current.min(), x_plot_current.max(), 300)
                
                # 카테고리 인덱스를 실제 농도로 변환 (선형 보간)
                x_conc_curve = np.interp(x_curve, x_plot_current, x_conc_values_comp)
                
                # 4PL 모델로 곡선 계산
                y_curve = four_parameter_logistic(
                    x_conc_curve,
                    fit_params_comp["bottom"],
                    fit_params_comp["top"],
                    fit_params_comp["ic50"],
                    fit_params_comp["hill_slope"]
                )
                
                # 실선 곡선 추가 (4PL 피팅 곡선)
                fig_compare.add_trace(go.Scatter(
                    x=x_curve,
                    y=y_curve,
                    mode='lines',
                    name=f"{label} (Fitted Curve)",
                    line=dict(color=color, width=3),
                    hovertemplate=f'<b>{label}</b><br>' +
                                 '<b>Viability:</b> %{y:.2f}%<br>' +
                                 '<extra></extra>',
                    legendgroup=label,
                    showlegend=False
                ))
    
    # 레이아웃 설정 (Individual Analysis와 동일한 스타일)
    fig_compare.update_layout(
        title=dict(text=title, font=dict(color='white')),
        xaxis_title=dict(text="<b>Treatment Condition</b>", font=dict(color='white')),
        yaxis_title=dict(text="<b>Cell Viability (% of CON)</b>", font=dict(color='white')),
        hovermode='closest',
        height=600,
        plot_bgcolor='rgba(0,0,0,0)',  # 투명 배경
        paper_bgcolor='rgba(0,0,0,0)',  # 투명 배경
        font=dict(color='white'),  # 기본 텍스트 색상
        legend=dict(
            yanchor="top",
            y=0.99,
            xanchor="left",
            x=0.01,
            font=dict(color='white')
        )
    )
    
    # Y축 설정: 0-120, 10 단위 틱 (다크 모드)
    fig_compare.update_yaxes(
        range=[0, 120],
        dtick=10,
        tick0=0,
        showgrid=False,
        linecolor='white',
        linewidth=2,
        tickfont=dict(color='white')
    )
    
    # X축 설정: 카테고리형 (모든 데이터셋의 실험 범위만 표시, 외삽 없음)
    # 가장 긴 레이블 리스트 찾기
    max_labels = []
    max_count = 0
    for data_dict in list_of_data_dicts:
        drug_profile = data_dict.get('drug_profile')
        if drug_profile:
            labels = drug_profile['concentrations']
            if len(labels) > max_count:
                max_count = len(labels)
                max_labels = labels
    
    if max_labels:
        tickvals = list(range(len(max_labels)))
        ticktext = max_labels
        fig_compare.update_xaxes(
            range=[-0.5, len(max_labels) - 0.5],
            tickvals=tickvals,
            ticktext=ticktext,
            showgrid=False,
            linecolor='white',
            linewidth=2,
            tickfont=dict(color='white')
        )
    else:
        # 기본값
        fig_compare.update_xaxes(
            range=[-0.5, 3.5],
            tickvals=[0, 1, 2, 3],
            ticktext=["PBS 1%", "30 uM", "60 uM", "90 uM"],
            showgrid=False,
            linecolor='white',
            linewidth=2,
            tickfont=dict(color='white')
        )
    
    return fig_compare


# ============================================================================
# Streamlit 앱 메인
# ============================================================================

def main():
    st.set_page_config(
        page_title="Cell Viability Dose-Response Analysis",
        page_icon="🧪",
        layout="wide"
    )
    
    st.title("🧪 Cell Viability Dose-Response Analysis")
    st.markdown("---")
    
    # 세션 상태 초기화
    if 'uploaded_files_data' not in st.session_state:
        st.session_state.uploaded_files_data = {}
    
    # ========================================================================
    # 사이드바
    # ========================================================================
    with st.sidebar:
        st.header("⚙️ Settings")
        
        # 파일 업로더
        st.subheader("📁 File Upload")
        uploaded_files = st.file_uploader(
            "Upload Excel files",
            type=['xlsx', 'xls'],
            accept_multiple_files=True
        )
        
        if uploaded_files:
            # 새로 업로드된 파일 처리
            for uploaded_file in uploaded_files:
                if uploaded_file.name not in st.session_state.uploaded_files_data:
                    with st.spinner(f"Processing {uploaded_file.name}..."):
                        processed_data = process_uploaded_file(uploaded_file)
                        if processed_data:
                            st.session_state.uploaded_files_data[uploaded_file.name] = processed_data
                            st.success(f"✓ {uploaded_file.name} loaded")
        
        st.markdown("---")
        
        # 설정
        st.subheader("📊 Display Settings")
        st.caption("📊 X-axis: Log Scale (고정)")
        include_zero = st.checkbox("Include CON in curve fit", value=True)
        fix_top_100 = st.checkbox("Fix Top to 100%", value=False)
        
        st.markdown("---")
        
        # 업로드된 파일 목록
        if st.session_state.uploaded_files_data:
            st.subheader("📋 Loaded Files")
            for filename in st.session_state.uploaded_files_data.keys():
                data = st.session_state.uploaded_files_data[filename]
                st.text(f"• {data['cell_type']} - {data['drug_name']}")
    
    # ========================================================================
    # 메인 영역
    # ========================================================================
    
    if not st.session_state.uploaded_files_data:
        st.info("👆 사이드바에서 Excel 파일을 업로드하세요.")
        st.markdown("""
        ### 사용 방법:
        1. **파일 업로드**: 사이드바에서 Excel 파일을 선택하세요.
        2. **시트 및 데이터 범위 요구사항**: 
           - Excel 파일에 **"분당A"** 시트가 반드시 있어야 합니다.
           - 데이터는 **C3:G48** 범위에 있어야 합니다.
           - **Row 3**: 헤더 행
           - **Rows 4-48**: 데이터 행
           - **Column C**: Experiment Count
           - **Column D**: Replicate ID
           - **Column E**: Concentration Label ('CON', 'PBS 1%', '30 uM', '60 uM', '90 uM' 등)
           - **Column F**: Raw Viability (숫자 값)
           - **Column G**: 무시됨
        3. **파일명 형식**: 
           - `(6과제-신장)신장생체조직칩_CCK8_HGMVEC_Cisplatin_251027.xlsx`
           - `CCK8_` 다음 단어가 Cell Type (예: HGMVEC)
           - 그 다음 단어가 Drug Name (예: Cisplatin)
        """)
        return
    
    # 탭 생성
    tab1, tab2 = st.tabs(["📊 Individual Analysis", "🔬 Comparison"])
    
    # ========================================================================
    # Tab 1: Individual Analysis
    # ========================================================================
    with tab1:
        st.header("Individual Analysis")
        
        # 파일 선택
        file_options = {
            f"{data['cell_type']} - {data['drug_name']}": filename
            for filename, data in st.session_state.uploaded_files_data.items()
        }
        
        selected_label = st.selectbox(
            "Select a file to analyze",
            options=list(file_options.keys())
        )
        
        if selected_label:
            selected_filename = file_options[selected_label]
            data = st.session_state.uploaded_files_data[selected_filename]
            
            # 요약 테이블
            st.subheader("📋 Data Summary")
            summary_df = data['summary'].copy()
            
            st.dataframe(summary_df, use_container_width=True)
            
            # 곡선 피팅을 위한 내부 데이터 준비
            # summary_df를 사용하여 곡선 피팅 (CON = 100% 보장)
            # summary_df는 이미 정규화된 평균값을 포함
            df_normalized = data['normalized_data']
            
            # summary_df에서 곡선 피팅용 데이터 준비
            # Concentration_uM 값 추출 (summary_df에는 없으므로 normalized_data에서)
            # summary_df의 순서대로 매칭
            x_fit_data = []
            y_fit_data = []
            
            for _, row in summary_df.iterrows():
                label = row['농도']
                # normalized_data에서 해당 레이블의 Concentration_uM 찾기
                matching = df_normalized[df_normalized['Concentration_Label'].str.strip() == str(label).strip()]
                if len(matching) > 0:
                    conc_uM = matching['Concentration_uM'].iloc[0]
                    if not np.isnan(conc_uM):
                        x_fit_data.append(conc_uM)
                        y_fit_data.append(row['평균'])
            
            if len(x_fit_data) > 0:
                x_fit = np.array(x_fit_data)
                y_fit = np.array(y_fit_data)
                
                # Zero point 처리 (Log Scale 고정)
                x_fit[x_fit == 0] = 1e-9
                
                fit_params, error_msg = fit_4pl_model(
                    x_fit, y_fit, include_zero=include_zero, fix_top_100=fix_top_100
                )
            else:
                fit_params, error_msg = None, "곡선 피팅을 위한 유효한 데이터가 없습니다."
            
            # 그래프
            st.subheader("📈 Dose-Response Curve")
            
            title = f"{data['cell_type']} - {data['drug_name']}"
            
            # summary_df를 직접 사용 (CON = 100% 보장된 데이터)
            drug_profile = data.get('drug_profile')
            df_normalized = data.get('normalized_data')
            fig = create_dose_response_plot(
                summary_df,
                fit_params,
                normalized_data=df_normalized,
                include_zero=include_zero,
                title=title,
                drug_profile=drug_profile
            )
            
            st.plotly_chart(fig, use_container_width=True)
            
            # 예측 도구
            if fit_params:
                st.subheader("🔮 Prediction Tool")
                
                # 예측 모드 선택
                pred_mode = st.radio(
                    "Prediction Mode",
                    ["Concentration → Viability", "Viability → Concentration"],
                    horizontal=True
                )
                
                col1, col2 = st.columns([1, 2])
                
                with col1:
                    if pred_mode == "Concentration → Viability":
                        # 약물 프로파일 가져오기
                        drug_profile = data.get('drug_profile')
                        max_conc = drug_profile['max_conc'] if drug_profile else 90.0
                        unit = drug_profile['unit'] if drug_profile else "uM"
                        target_order = drug_profile['concentrations'] if drug_profile else ["PBS 1%", "30 uM", "60 uM", "90 uM"]
                        
                        # 슬라이더 포맷팅 (외삽 범위 확장: 최대 농도의 150%)
                        min_conc = float(max(1e-9, np.min(x_fit[x_fit > 0])))
                        max_conc_slider = max_conc * 1.5  # 외삽 범위 확장
                        default_conc = float(fit_params['ic50'])
                        
                        pred_conc = st.slider(
                            f"Concentration ({unit})",
                            min_value=min_conc,
                            max_value=max_conc_slider,
                            value=default_conc,
                            format="%.2f" if default_conc >= 0.01 and default_conc < 1000 else "%.2e"
                        )
                        
                        # 예측 값 계산 (실험 범위 내: 스플라인, 외삽: 4PL 모델, Log Scale)
                        visual_y = None
                        if not np.isnan(pred_conc):
                            df_normalized_pred_col1 = data.get('normalized_data')
                            if pred_conc <= max_conc:
                                # 실험 범위 내: 스플라인 사용 (Log Scale)
                                x_plot_points = []
                                y_plot_points = []
                                
                                for target_label in target_order:
                                    mask = summary_df['농도'].str.strip() == target_label
                                    if mask.any():
                                        row = summary_df[mask].iloc[0]
                                        
                                        # 실제 농도 값 가져오기
                                        conc_value = 0.0
                                        if df_normalized_pred_col1 is not None:
                                            matching_pred_col1 = df_normalized_pred_col1[df_normalized_pred_col1['Concentration_Label'].str.strip() == target_label]
                                            if len(matching_pred_col1) > 0:
                                                conc_value = matching_pred_col1['Concentration_uM'].iloc[0]
                                                if np.isnan(conc_value):
                                                    conc_value = 0.0
                                        
                                        # Log Scale: 0 농도는 1e-9로 처리
                                        if conc_value == 0:
                                            conc_value = 1e-9
                                        
                                        x_plot_points.append(conc_value)
                                        y_plot_points.append(row['평균'])
                                
                                # 스플라인 생성 (그래프와 동일한 방식: 카테고리 인덱스 기반)
                                # col1에서는 Y 값만 계산하므로, 그래프와 동일한 로직 사용
                                if len(y_plot_points) >= 2:
                                    # 카테고리 인덱스와 Y 값으로 스플라인 생성 (그래프와 동일)
                                    # target_order의 인덱스를 사용
                                    x_idx_col1 = []
                                    y_plot_array_col1 = []
                                    
                                    for idx, target_label in enumerate(target_order):
                                        mask_col1 = summary_df['농도'].str.strip() == target_label
                                        if mask_col1.any():
                                            row_col1 = summary_df[mask_col1].iloc[0]
                                            x_idx_col1.append(idx)
                                            y_plot_array_col1.append(row_col1['평균'])
                                    
                                    if len(x_idx_col1) >= 2:
                                        try:
                                            x_idx_array_col1 = np.array(x_idx_col1)
                                            y_array_col1 = np.array(y_plot_array_col1)
                                            
                                            k_value = min(3, len(x_idx_array_col1) - 1)
                                            if k_value < 1:
                                                k_value = 1
                                            
                                            # 카테고리 인덱스 기반 스플라인 생성 (그래프와 동일)
                                            spline_col1 = make_interp_spline(x_idx_array_col1, y_array_col1, k=k_value)
                                            
                                            # 예측 농도를 카테고리 인덱스로 변환
                                            pred_conc_log_col1 = pred_conc
                                            if pred_conc_log_col1 == 0:
                                                pred_conc_log_col1 = 1e-9
                                            
                                            # Log Scale 농도 값으로 인덱스 변환
                                            x_conc_array_col1 = np.array(x_plot_points)
                                            log_x_conc_col1 = np.log10(x_conc_array_col1)
                                            log_pred_conc_col1 = np.log10(pred_conc_log_col1)
                                            
                                            visual_x_col1 = np.interp(log_pred_conc_col1, log_x_conc_col1, x_idx_array_col1)
                                            visual_x_col1 = max(x_idx_array_col1.min(), min(x_idx_array_col1.max(), visual_x_col1))
                                            
                                            # 그래프와 동일한 스플라인으로 Y 값 계산
                                            visual_y = float(spline_col1(visual_x_col1))
                                            visual_y = max(0.0, visual_y)
                                        except Exception as e:
                                            # 실패 시 선형 보간
                                            pred_conc_log_col1 = pred_conc
                                            if pred_conc_log_col1 == 0:
                                                pred_conc_log_col1 = 1e-9
                                            
                                            x_conc_array_col1 = np.array(x_plot_points)
                                            log_x_conc_col1 = np.log10(x_conc_array_col1)
                                            log_pred_conc_col1 = np.log10(pred_conc_log_col1)
                                            
                                            visual_x_col1 = np.interp(log_pred_conc_col1, log_x_conc_col1, x_idx_col1)
                                            visual_x_col1 = max(x_idx_col1[0], min(x_idx_col1[-1], visual_x_col1))
                                            visual_y = np.interp(visual_x_col1, x_idx_col1, y_plot_array_col1)
                                            visual_y = max(0.0, visual_y)
                            else:
                                # 외삽 범위: 4PL 모델 사용
                                visual_y = four_parameter_logistic(
                                    pred_conc,
                                    fit_params["bottom"],
                                    fit_params["top"],
                                    fit_params["ic50"],
                                    fit_params["hill_slope"]
                                )
                                # Y 값이 음수가 되지 않도록 제한
                                visual_y = max(0.0, visual_y)
                            
                            # 메트릭 표시 (col1 안에서)
                            if visual_y is not None:
                                st.metric("Predicted Viability", f"{visual_y:.2f}%")
                                
                                # 외삽 경고 메시지
                                if pred_conc > max_conc:
                                    st.caption(f"⚠️ Extrapolation: Prediction beyond {max_conc} {unit} has higher uncertainty.")
                    else:
                        # Viability → Concentration
                        min_viability = max(0, fit_params["bottom"] + 1)
                        max_viability = min(100, fit_params["top"] - 1)
                        
                        pred_viability = st.slider(
                            "Target Viability (%)",
                            min_value=float(min_viability),
                            max_value=float(max_viability),
                            value=50.0,
                            step=1.0
                        )
                        
                        # 역함수로 농도 계산
                        def find_concentration_for_viability(target_viability, fit_params):
                            bottom = fit_params['bottom']
                            top = fit_params['top']
                            ic50 = fit_params['ic50']
                            hill = fit_params['hill_slope']
                            
                            if target_viability <= bottom or target_viability >= top:
                                return np.nan
                            
                            ratio = (top - bottom) / (target_viability - bottom)
                            if ratio <= 1:
                                return np.nan
                            
                            conc = ic50 * ((ratio - 1) ** (1 / hill))
                            return conc
                        
                        pred_conc = find_concentration_for_viability(pred_viability, fit_params)
                        
                        # 메트릭 표시 (col1 안에서)
                        if not np.isnan(pred_conc):
                            # 농도 포맷팅
                            if pred_conc >= 0.01 and pred_conc < 1000:
                                conc_str = f"{pred_conc:.2f}"
                            else:
                                conc_str = f"{pred_conc:.2e}"
                            st.metric("Required Concentration", f"{conc_str} uM")
                
                with col2:
                    # 예측 포인트를 그래프에 추가
                    drug_profile = data.get('drug_profile')
                    fig_pred = create_dose_response_plot(
                        summary_df,
                        fit_params,
                        normalized_data=df_normalized,
                        include_zero=include_zero,
                        title=title,
                        drug_profile=drug_profile
                    )
                    
                    # 스플라인을 사용하여 시각적 선을 따라가도록 예측 마커 위치 계산
                    visual_x = None
                    visual_y = None
                    conc_str = None
                    
                    if not np.isnan(pred_conc):
                        # 약물 프로파일 가져오기
                        drug_profile = data.get('drug_profile')
                        max_conc = drug_profile['max_conc'] if drug_profile else 90.0
                        unit = drug_profile['unit'] if drug_profile else "uM"
                        target_order = drug_profile['concentrations'] if drug_profile else ["PBS 1%", "30 uM", "60 uM", "90 uM"]
                        
                        # 예측 농도에 대한 시각적 X 좌표 계산 (카테고리 인덱스 기반)
                        # 농도를 카테고리 인덱스로 변환
                        df_normalized_pred = data.get('normalized_data')
                        x_plot_points_idx = []  # 카테고리 인덱스
                        y_plot_points = []
                        x_conc_values_pred = []  # 실제 농도 값 (스플라인용)
                        
                        for i, target_label in enumerate(target_order):
                            mask = summary_df['농도'].str.strip() == target_label
                            if mask.any():
                                row = summary_df[mask].iloc[0]
                                
                                x_plot_points_idx.append(i)
                                y_plot_points.append(row['평균'])
                                
                                # 실제 농도 값 가져오기
                                conc_value = 0.0
                                if df_normalized_pred is not None:
                                    matching_pred = df_normalized_pred[df_normalized_pred['Concentration_Label'].str.strip() == target_label]
                                    if len(matching_pred) > 0:
                                        conc_value = matching_pred['Concentration_uM'].iloc[0]
                                        if np.isnan(conc_value):
                                            conc_value = 0.0
                                
                                # Log Scale: 0 농도는 1e-9로 처리
                                if conc_value == 0:
                                    conc_value = 1e-9
                                
                                x_conc_values_pred.append(conc_value)
                        
                        # 실험 범위 내와 외삽 범위 구분
                        if pred_conc <= max_conc:
                            # 실험 범위 내: 스플라인 사용 (그래프와 동일한 방식)
                            if len(y_plot_points) >= 2 and len(x_plot_points_idx) == len(y_plot_points):
                                try:
                                    # 그래프와 동일하게 카테고리 인덱스 기반 스플라인 생성
                                    x_idx_array = np.array(x_plot_points_idx)
                                    y_plot_array = np.array(y_plot_points)
                                    
                                    k_value = min(3, len(x_idx_array) - 1)
                                    if k_value < 1:
                                        k_value = 1
                                    
                                    # 카테고리 인덱스로 스플라인 생성 (그래프와 동일)
                                    spline_idx = make_interp_spline(x_idx_array, y_plot_array, k=k_value)
                                    
                                    # 예측 농도를 카테고리 인덱스로 변환
                                    pred_conc_log = pred_conc
                                    if pred_conc_log == 0:
                                        pred_conc_log = 1e-9
                                    
                                    # Log Scale 농도 값 배열
                                    x_conc_array = np.array(x_conc_values_pred)
                                    
                                    # Log Scale에서 카테고리 인덱스로 정확히 변환
                                    # 로그 공간에서 선형 보간
                                    log_x_conc = np.log10(x_conc_array)
                                    log_pred_conc = np.log10(pred_conc_log)
                                    
                                    # 로그 공간에서 인덱스 보간 (정확한 변환)
                                    visual_x = np.interp(log_pred_conc, log_x_conc, x_idx_array)
                                    
                                    # visual_x가 범위를 벗어나지 않도록 제한
                                    visual_x = max(x_idx_array.min(), min(x_idx_array.max(), visual_x))
                                    
                                    # 그래프와 동일한 스플라인으로 Y 값 계산
                                    visual_y = float(spline_idx(visual_x))
                                    
                                    # Y 값이 음수가 되지 않도록 제한 (0 이상)
                                    visual_y = max(0.0, visual_y)
                                    
                                except Exception as e:
                                    # 실패 시 선형 보간 사용 (그래프의 fallback과 동일)
                                    pred_conc_log = pred_conc
                                    if pred_conc_log == 0:
                                        pred_conc_log = 1e-9
                                    
                                    x_conc_array = np.array(x_conc_values_pred)
                                    log_x_conc = np.log10(x_conc_array)
                                    log_pred_conc = np.log10(pred_conc_log)
                                    
                                    visual_x = np.interp(log_pred_conc, log_x_conc, x_plot_points_idx)
                                    # visual_x 범위 제한
                                    visual_x = max(x_plot_points_idx[0], min(x_plot_points_idx[-1], visual_x))
                                    # 선형 보간으로 Y 값 계산 (그래프의 fallback과 동일)
                                    visual_y = np.interp(visual_x, x_plot_points_idx, y_plot_points)
                                    # Y 값이 음수가 되지 않도록 제한
                                    visual_y = max(0.0, visual_y)
                            else:
                                # 데이터 포인트 부족 시 4PL 모델 사용
                                visual_y = four_parameter_logistic(
                                    pred_conc,
                                    fit_params["bottom"],
                                    fit_params["top"],
                                    fit_params["ic50"],
                                    fit_params["hill_slope"]
                                )
                                # Y 값이 음수가 되지 않도록 제한
                                visual_y = max(0.0, visual_y)
                                
                                # 카테고리 인덱스로 변환 (Log Scale 고려)
                                pred_conc_log = pred_conc
                                if pred_conc_log == 0:
                                    pred_conc_log = 1e-9
                                
                                x_conc_array = np.array(x_conc_values_pred)
                                if len(x_conc_array) > 0:
                                    log_x_conc = np.log10(x_conc_array)
                                    log_pred_conc = np.log10(pred_conc_log)
                                    visual_x = np.interp(log_pred_conc, log_x_conc, x_plot_points_idx)
                                    # visual_x 범위 제한
                                    visual_x = max(x_plot_points_idx[0], min(x_plot_points_idx[-1], visual_x))
                                else:
                                    visual_x = (pred_conc / max_conc) * (len(target_order) - 1)
                                    visual_x = max(0.0, min(len(target_order) - 1, visual_x))
                        else:
                            # 외삽 범위: 4PL 모델 사용 (점선 곡선과 일치)
                            visual_y = four_parameter_logistic(
                                pred_conc,
                                fit_params["bottom"],
                                fit_params["top"],
                                fit_params["ic50"],
                                fit_params["hill_slope"]
                            )
                            # Y 값이 음수가 되지 않도록 제한
                            visual_y = max(0.0, visual_y)
                            
                            # 외삽 영역 인덱스 (Log Scale 고려)
                            max_x_idx = len(target_order) - 1
                            if len(x_conc_values_pred) > 0:
                                max_conc_actual = max(x_conc_values_pred)
                                pred_conc_log = pred_conc
                                if pred_conc_log == 0:
                                    pred_conc_log = 1e-9
                                
                                # 로그 공간에서 외삽 인덱스 계산
                                log_max_conc = np.log10(max_conc_actual)
                                log_pred_conc = np.log10(pred_conc_log)
                                log_ratio = (log_pred_conc - log_max_conc) / (np.log10(max_conc * 1.5) - log_max_conc)
                                visual_x = max_x_idx + log_ratio * 2.0
                            else:
                                visual_x = max_x_idx + (pred_conc / max_conc - 1.0) * 2.0
                        
                        # 농도 포맷팅 (과학적 표기법 제거)
                        if pred_conc >= 0.01 and pred_conc < 1000:
                            conc_str = f"{pred_conc:.2f}"
                        else:
                            conc_str = f"{pred_conc:.2e}"
                        
                        # 5. 예측 마커를 곡선 위에 표시 (카테고리 인덱스)
                        fig_pred.add_trace(go.Scatter(
                            x=[visual_x],
                            y=[visual_y],
                            mode='markers',
                            name='Prediction',
                            marker=dict(size=15, color='orange', symbol='star'),
                            hovertemplate=f'<b>Concentration:</b> {conc_str} {unit}<br>' +
                                         f'<b>Viability:</b> {visual_y:.2f}%<br>' +
                                         '<extra></extra>'
                        ))
                    
                    st.plotly_chart(fig_pred, use_container_width=True)
                
                # 데이터 내보내기 옵션
                with st.expander("💾 Export Results"):
                    export_col1, export_col2 = st.columns(2)
                    
                    with export_col1:
                        # 요약 데이터 CSV
                        csv_summary = summary_df.to_csv(index=False)
                        st.download_button(
                            label="📥 Download Summary (CSV)",
                            data=csv_summary,
                            file_name=f"{data['cell_type']}_{data['drug_name']}_summary.csv",
                            mime="text/csv"
                        )
                    
                    with export_col2:
                        # 전체 정규화 데이터 CSV (Calculated_Norm_Viability 사용)
                        csv_full = data['normalized_data'][['Concentration_Label', 'Concentration_uM', 'Calculated_Norm_Viability']].copy()
                        csv_full = csv_full.rename(columns={'Calculated_Norm_Viability': 'Normalized_Viability'})
                        csv_full = csv_full.to_csv(index=False)
                        st.download_button(
                            label="📥 Download Full Data (CSV)",
                            data=csv_full,
                            file_name=f"{data['cell_type']}_{data['drug_name']}_full_data.csv",
                            mime="text/csv"
                        )
    
    # ========================================================================
    # Tab 2: Comparison
    # ========================================================================
    with tab2:
        st.header("Comparison Analysis")
        
        # 다중 파일 선택
        available_files = list(st.session_state.uploaded_files_data.keys())
        
        selected_files = st.multiselect(
            "Select files to compare",
            options=available_files,
            format_func=lambda x: f"{st.session_state.uploaded_files_data[x]['cell_type']} - {st.session_state.uploaded_files_data[x]['drug_name']}"
        )
        
        if len(selected_files) < 2:
            st.info("비교를 위해 최소 2개의 파일을 선택하세요.")
        else:
            # 비교 그래프
            st.subheader("📈 Overlay Comparison")
            
            # 선택된 파일들의 데이터 딕셔너리 리스트 생성
            list_of_data_dicts = [
                st.session_state.uploaded_files_data[filename]
                for filename in selected_files
            ]
            
            # 비교 그래프 생성 (Individual Analysis와 동일한 스타일, 0-90 uM 범위)
            fig_compare = create_comparison_plot(
                list_of_data_dicts,
                title="Dose-Response Comparison"
            )
            
            st.plotly_chart(fig_compare, use_container_width=True)
            
            # IC50 랭킹 테이블
            st.subheader("📊 IC50 Ranking")
            
            ic50_results = []
            
            for filename in selected_files:
                data = st.session_state.uploaded_files_data[filename]
                summary_df_comp = data['summary']
                df_normalized = data['normalized_data']
                
                # 곡선 피팅용 데이터 준비
                x_fit_data = []
                y_fit_data = []
                
                for _, row in summary_df_comp.iterrows():
                    label = row['농도']
                    matching = df_normalized[df_normalized['Concentration_Label'].str.strip() == str(label).strip()]
                    if len(matching) > 0:
                        conc_uM = matching['Concentration_uM'].iloc[0]
                        if not np.isnan(conc_uM):
                            x_fit_data.append(conc_uM)
                            y_fit_data.append(row['평균'])
                
                if len(x_fit_data) > 0:
                    x_data = np.array(x_fit_data)
                    y_mean = np.array(y_fit_data)
                    
                    # Zero point 처리 (Log Scale 고정)
                    x_plot = x_data.copy()
                    x_plot[x_plot == 0] = 1e-9
                    
                    # 곡선 피팅
                    fit_params, _ = fit_4pl_model(x_plot, y_mean, include_zero=include_zero, fix_top_100=fix_top_100)
                    
                    if fit_params:
                        # IC50 포맷팅 (과학적 표기법 제거)
                        ic50_value = fit_params['ic50']
                        if ic50_value >= 0.01 and ic50_value < 1000:
                            ic50_formatted = f"{ic50_value:.2f}"
                        else:
                            ic50_formatted = f"{ic50_value:.2e}"
                        
                        ic50_results.append({
                            "Cell Type": data['cell_type'],
                            "Drug": data['drug_name'],
                            "IC50 (uM)": ic50_formatted,
                            "_IC50_numeric": ic50_value,  # 정렬용 (숨김)
                            "R²": f"{fit_params['r2']:.4f}",
                            "Hill Slope": f"{fit_params['hill_slope']:.3f}"
                        })
            
            # IC50 랭킹 테이블
            if ic50_results:
                df_ranking = pd.DataFrame(ic50_results)
                
                # 숫자 값으로 정렬
                df_ranking = df_ranking.sort_values("_IC50_numeric")
                # 정렬용 컬럼 제거
                df_ranking = df_ranking.drop(columns=['_IC50_numeric'])
                df_ranking.index = range(1, len(df_ranking) + 1)
                
                st.dataframe(df_ranking, use_container_width=True)
                
                st.caption("💡 낮은 IC50 값 = 높은 독성 (More Toxic)")


if __name__ == "__main__":
    main()

