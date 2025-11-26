# FTIR Analysis Flask Application

A comprehensive web application for analyzing FTIR (Fourier Transform Infrared) spectroscopy data from treated bacterial samples.

## Features

- **Upload & Process**: Upload up to 3 FTIR CSV files
- **Raw Spectrum Visualization**: Display unprocessed spectral data
- **Noise Reduction**: Apply Savitzky-Golay filter for cleaner analysis
- **Peak Detection**: Automatic identification of absorption peaks
- **Functional Group Analysis**: Identify proteins, lipids, carbohydrates, nucleic acids
- **Heavy Metal Analysis**: Detect metal-biomolecule binding regions
- **Comparative Analysis**: Compare peaks across all samples
- **Clean Visualizations**: Professional, publication-ready plots

## Installation

1. Install dependencies:
```bash
pip install -r requirements.txt
```

2. Run the application:
```bash
python app.py
```

3. Open your browser and navigate to:
```
http://localhost:5000
```

## Usage

1. Click "Choose Files" and select exactly 3 FTIR CSV files
2. Each CSV should have two columns: wavenumber (cm⁻¹) and transmittance (%T)
3. Click "Analyze Samples" to process the data
4. View comprehensive analysis results including:
   - Raw and filtered spectra
   - Peak detection with annotations
   - Detailed peak tables
   - Functional group assignments
   - Heavy metal binding regions
   - Comparative analysis across samples

## FTIR Regions Analyzed

### Functional Groups
- O-H stretch (alcohols, phenols): 3200-3600 cm⁻¹
- N-H stretch (amines, amides): 3100-3500 cm⁻¹
- C-H stretch (alkanes): 2850-3000 cm⁻¹
- Amide I (proteins): 1600-1690 cm⁻¹
- Amide II (proteins): 1510-1580 cm⁻¹
- C-O stretch (carbohydrates): 1000-1150 cm⁻¹
- Phosphate (nucleic acids): 1200-1300 cm⁻¹

### Heavy Metal Binding Regions
- Metal-O bonds: 400-700 cm⁻¹
- Metal-N bonds: 700-900 cm⁻¹
- Phosphate-metal complexes: 900-1200 cm⁻¹
- Carboxylate-metal complexes: 1300-1600 cm⁻¹

## File Structure

```
.
├── app.py                  # Main Flask application
├── requirements.txt        # Python dependencies
├── templates/
│   ├── index.html         # Upload page
│   └── results.html       # Results page
├── static/
│   └── style.css          # CSS styling
└── uploads/               # Temporary upload storage
```

## Technologies

- **Backend**: Flask (Python)
- **Data Processing**: Pandas, NumPy
- **Signal Processing**: SciPy (Savitzky-Golay filter, peak detection)
- **Visualization**: Matplotlib, Seaborn
- **Frontend**: HTML5, CSS3, JavaScript

## Output

The analysis provides:

1. **Visual Plots**
   - Raw FTIR spectra overlay
   - Filtered spectra comparison
   - Individual peak detection plots

2. **Data Tables**
   - Top peaks by prominence
   - Wavenumber and transmittance values
   - Functional group assignments
   - Heavy metal region identification

3. **Comparative Analysis**
   - Shared peaks across samples
   - Sample-specific features
   - Biomolecular interpretation

## Notes

- Designed for bacterial sample analysis after heavy metal treatment
- No reference sample required - analyzes treated samples comparatively
- Peak detection parameters optimized for FTIR data
- Clean, professional visualizations suitable for research presentations

## Author

FTIR Analysis Tool for Bacterial Sample Studies
