from flask import Flask, render_template, request, jsonify
import os
import pandas as pd
import numpy as np
from scipy.signal import savgol_filter, find_peaks
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
from werkzeug.utils import secure_filename
import base64
from io import BytesIO
import json

app = Flask(__name__)
app.config['UPLOAD_FOLDER'] = 'uploads'
app.config['MAX_CONTENT_LENGTH'] = 16 * 1024 * 1024  # 16MB max file size

# Create uploads directory if it doesn't exist
os.makedirs(app.config['UPLOAD_FOLDER'], exist_ok=True)

# Set style for all plots
sns.set_style("whitegrid")
plt.rcParams['figure.facecolor'] = 'white'
plt.rcParams['axes.facecolor'] = 'white'
plt.rcParams['font.size'] = 10
plt.rcParams['axes.labelsize'] = 12
plt.rcParams['axes.titlesize'] = 14
plt.rcParams['xtick.labelsize'] = 10
plt.rcParams['ytick.labelsize'] = 10
plt.rcParams['legend.fontsize'] = 10

# FTIR functional group assignments
FUNCTIONAL_GROUPS = {
    'O-H stretch (alcohols, phenols)': (3200, 3600),
    'N-H stretch (amines, amides)': (3100, 3500),
    'C-H stretch (alkanes)': (2850, 3000),
    'C=O stretch (carbonyl)': (1650, 1750),
    'Amide I (proteins)': (1600, 1690),
    'Amide II (proteins)': (1510, 1580),
    'C-H bend (alkanes)': (1350, 1480),
    'C-O stretch (carbohydrates)': (1000, 1150),
    'Phosphate (nucleic acids)': (1200, 1300),
    'Polysaccharides': (1000, 1200),
    'Lipids': (2800, 3000),
    'Aromatic C=C': (1450, 1600)
}

# Heavy metal binding regions
HEAVY_METAL_REGIONS = {
    'Metal-O bonds': (400, 700),
    'Metal-N bonds': (700, 900),
    'Phosphate-metal complexes': (900, 1200),
    'Carboxylate-metal complexes': (1300, 1600)
}

def read_ftir_data(filepath):
    """Read FTIR CSV file and return wavenumber and transmittance arrays."""
    df = pd.read_csv(filepath)
    wavenumber = df.iloc[:, 0].values
    transmittance = df.iloc[:, 1].values
    return wavenumber, transmittance

def apply_savgol_filter(transmittance, window_length=11, polyorder=3):
    """Apply Savitzky-Golay filter for noise reduction."""
    # Ensure window_length is odd
    if window_length % 2 == 0:
        window_length += 1
    # Ensure window_length is not larger than data
    window_length = min(window_length, len(transmittance) - 1)
    if window_length % 2 == 0:
        window_length -= 1
    if window_length < polyorder + 2:
        window_length = polyorder + 2
        if window_length % 2 == 0:
            window_length += 1
    
    return savgol_filter(transmittance, window_length, polyorder)

def detect_peaks(wavenumber, transmittance, prominence=2, distance=10):
    """Detect peaks in the FTIR spectrum."""
    # For transmittance, we want to find minima (absorption peaks)
    # So we invert the signal
    inverted = -transmittance
    peaks, properties = find_peaks(inverted, prominence=prominence, distance=distance)
    
    # Get peak information
    peak_info = []
    for idx in peaks:
        peak_info.append({
            'wavenumber': wavenumber[idx],
            'transmittance': transmittance[idx],
            'prominence': properties['prominences'][np.where(peaks == idx)[0][0]]
        })
    
    # Sort by prominence (strongest peaks first)
    peak_info.sort(key=lambda x: x['prominence'], reverse=True)
    
    return peak_info

def identify_functional_groups(peak_wavenumber):
    """Identify functional groups based on peak wavenumber."""
    identified = []
    for group_name, (lower, upper) in FUNCTIONAL_GROUPS.items():
        if lower <= peak_wavenumber <= upper:
            identified.append(group_name)
    return identified

def identify_heavy_metal_regions(peak_wavenumber):
    """Identify potential heavy metal binding regions."""
    identified = []
    for region_name, (lower, upper) in HEAVY_METAL_REGIONS.items():
        if lower <= peak_wavenumber <= upper:
            identified.append(region_name)
    return identified

def plot_to_base64(fig):
    """Convert matplotlib figure to base64 string."""
    buf = BytesIO()
    fig.savefig(buf, format='png', dpi=150, bbox_inches='tight')
    buf.seek(0)
    img_base64 = base64.b64encode(buf.read()).decode('utf-8')
    buf.close()
    plt.close(fig)
    return img_base64

def plot_raw_spectra(data_dict):
    """Plot raw FTIR spectra for all samples."""
    fig, ax = plt.subplots(figsize=(14, 6))
    
    colors = ['#2E86AB', '#A23B72', '#F18F01']
    
    for idx, (name, data) in enumerate(data_dict.items()):
        wavenumber, transmittance = data
        ax.plot(wavenumber, transmittance, label=name, color=colors[idx], linewidth=1.5, alpha=0.8)
    
    ax.set_xlabel('Wavenumber (cm⁻¹)', fontweight='bold')
    ax.set_ylabel('Transmittance (%T)', fontweight='bold')
    ax.set_title('Raw FTIR Spectra - All Samples', fontweight='bold', fontsize=16)
    ax.legend(loc='best', framealpha=0.9)
    ax.grid(True, alpha=0.3, linestyle='--')
    ax.invert_xaxis()
    
    return plot_to_base64(fig)

def plot_filtered_spectra(data_dict):
    """Plot Savitzky-Golay filtered FTIR spectra."""
    fig, ax = plt.subplots(figsize=(14, 6))
    
    colors = ['#2E86AB', '#A23B72', '#F18F01']
    
    for idx, (name, data) in enumerate(data_dict.items()):
        wavenumber, transmittance = data
        filtered = apply_savgol_filter(transmittance)
        ax.plot(wavenumber, filtered, label=f'{name} (Filtered)', color=colors[idx], linewidth=1.5, alpha=0.8)
    
    ax.set_xlabel('Wavenumber (cm⁻¹)', fontweight='bold')
    ax.set_ylabel('Transmittance (%T)', fontweight='bold')
    ax.set_title('Savitzky-Golay Filtered FTIR Spectra', fontweight='bold', fontsize=16)
    ax.legend(loc='best', framealpha=0.9)
    ax.grid(True, alpha=0.3, linestyle='--')
    ax.invert_xaxis()
    
    return plot_to_base64(fig)

def plot_peaks_comparison(data_dict, peaks_dict):
    """Plot all spectra with detected peaks marked."""
    fig, axes = plt.subplots(3, 1, figsize=(14, 12))
    
    colors = ['#2E86AB', '#A23B72', '#F18F01']
    
    for idx, ((name, data), ax) in enumerate(zip(data_dict.items(), axes)):
        wavenumber, transmittance = data
        filtered = apply_savgol_filter(transmittance)
        peaks = peaks_dict[name]
        
        # Plot filtered spectrum
        ax.plot(wavenumber, filtered, label=f'{name}', color=colors[idx], linewidth=1.5, alpha=0.8)
        
        # Mark top 20 peaks
        top_peaks = peaks[:20]
        peak_wavenumbers = [p['wavenumber'] for p in top_peaks]
        peak_transmittances = [p['transmittance'] for p in top_peaks]
        
        ax.scatter(peak_wavenumbers, peak_transmittances, color='red', s=50, 
                  zorder=5, alpha=0.7, label=f'Peaks ({len(top_peaks)})')
        
        # Annotate top 5 peaks
        for i, peak in enumerate(top_peaks[:5]):
            ax.annotate(f"{peak['wavenumber']:.0f}", 
                       xy=(peak['wavenumber'], peak['transmittance']),
                       xytext=(0, -15), textcoords='offset points',
                       ha='center', fontsize=8, color='darkred',
                       bbox=dict(boxstyle='round,pad=0.3', facecolor='yellow', alpha=0.7))
        
        ax.set_xlabel('Wavenumber (cm⁻¹)', fontweight='bold')
        ax.set_ylabel('Transmittance (%T)', fontweight='bold')
        ax.set_title(f'{name} - Peak Detection', fontweight='bold', fontsize=12)
        ax.legend(loc='best', framealpha=0.9)
        ax.grid(True, alpha=0.3, linestyle='--')
        ax.invert_xaxis()
    
    plt.tight_layout()
    return plot_to_base64(fig)

def analyze_functional_groups(peaks_dict):
    """Analyze functional groups across all samples."""
    analysis = {}
    
    for sample_name, peaks in peaks_dict.items():
        group_counts = {}
        for peak in peaks[:30]:  # Analyze top 30 peaks
            groups = identify_functional_groups(peak['wavenumber'])
            for group in groups:
                if group not in group_counts:
                    group_counts[group] = []
                group_counts[group].append({
                    'wavenumber': peak['wavenumber'],
                    'transmittance': peak['transmittance'],
                    'prominence': peak['prominence']
                })
        analysis[sample_name] = group_counts
    
    return analysis

def analyze_heavy_metals(peaks_dict):
    """Analyze potential heavy metal binding regions."""
    analysis = {}
    
    for sample_name, peaks in peaks_dict.items():
        metal_regions = {}
        for peak in peaks[:30]:
            regions = identify_heavy_metal_regions(peak['wavenumber'])
            for region in regions:
                if region not in metal_regions:
                    metal_regions[region] = []
                metal_regions[region].append({
                    'wavenumber': peak['wavenumber'],
                    'transmittance': peak['transmittance'],
                    'prominence': peak['prominence']
                })
        analysis[sample_name] = metal_regions
    
    return analysis

def comparative_peak_analysis(peaks_dict):
    """Perform comparative analysis of peaks across samples."""
    # Get all unique wavenumber ranges (±10 cm-1 tolerance)
    all_peaks = []
    for sample_name, peaks in peaks_dict.items():
        for peak in peaks[:30]:
            all_peaks.append({
                'sample': sample_name,
                'wavenumber': peak['wavenumber'],
                'transmittance': peak['transmittance'],
                'prominence': peak['prominence']
            })
    
    # Group similar peaks across samples
    peak_groups = []
    tolerance = 10
    
    for peak in all_peaks:
        matched = False
        for group in peak_groups:
            # Check if this peak matches any peak in the group
            if any(abs(peak['wavenumber'] - p['wavenumber']) <= tolerance for p in group):
                group.append(peak)
                matched = True
                break
        
        if not matched:
            peak_groups.append([peak])
    
    # Analyze groups that appear in multiple samples
    comparative = []
    for group in peak_groups:
        samples_present = list(set([p['sample'] for p in group]))
        if len(samples_present) >= 2:  # Present in at least 2 samples
            avg_wavenumber = np.mean([p['wavenumber'] for p in group])
            comparative.append({
                'wavenumber': avg_wavenumber,
                'samples': samples_present,
                'count': len(samples_present),
                'peaks': group,
                'functional_groups': identify_functional_groups(avg_wavenumber),
                'metal_regions': identify_heavy_metal_regions(avg_wavenumber)
            })
    
    # Sort by number of samples (shared peaks first)
    comparative.sort(key=lambda x: x['count'], reverse=True)
    
    return comparative

@app.route('/')
def index():
    return render_template('index.html')

@app.route('/analyze', methods=['POST'])
def analyze():
    if 'files[]' not in request.files:
        return jsonify({'error': 'No files uploaded'}), 400
    
    files = request.files.getlist('files[]')
    
    if len(files) != 3:
        return jsonify({'error': 'Please upload exactly 3 files'}), 400
    
    # Read and process data
    data_dict = {}
    for idx, file in enumerate(files):
        if file.filename == '':
            return jsonify({'error': 'Empty filename'}), 400
        
        filename = secure_filename(file.filename)
        filepath = os.path.join(app.config['UPLOAD_FOLDER'], filename)
        file.save(filepath)
        
        wavenumber, transmittance = read_ftir_data(filepath)
        sample_name = f"Sample {idx + 1}"
        data_dict[sample_name] = (wavenumber, transmittance)
    
    # Detect peaks in filtered data
    peaks_dict = {}
    for name, (wavenumber, transmittance) in data_dict.items():
        filtered = apply_savgol_filter(transmittance)
        peaks = detect_peaks(wavenumber, filtered, prominence=2, distance=10)
        peaks_dict[name] = peaks
    
    # Generate plots
    raw_plot = plot_raw_spectra(data_dict)
    filtered_plot = plot_filtered_spectra(data_dict)
    peaks_plot = plot_peaks_comparison(data_dict, peaks_dict)
    
    # Perform analyses
    functional_groups = analyze_functional_groups(peaks_dict)
    heavy_metals = analyze_heavy_metals(peaks_dict)
    comparative = comparative_peak_analysis(peaks_dict)
    
    # Prepare peak data for display
    peaks_display = {}
    for name, peaks in peaks_dict.items():
        peaks_display[name] = [{
            'wavenumber': f"{p['wavenumber']:.2f}",
            'transmittance': f"{p['transmittance']:.2f}",
            'prominence': f"{p['prominence']:.2f}",
            'functional_groups': identify_functional_groups(p['wavenumber']),
            'metal_regions': identify_heavy_metal_regions(p['wavenumber'])
        } for p in peaks[:30]]
    
    results = {
        'raw_plot': raw_plot,
        'filtered_plot': filtered_plot,
        'peaks_plot': peaks_plot,
        'peaks': peaks_display,
        'functional_groups': functional_groups,
        'heavy_metals': heavy_metals,
        'comparative': comparative[:20]  # Top 20 comparative peaks
    }
    
    return render_template('results.html', results=results)

if __name__ == '__main__':
    app.run(debug=True, port=5000)
