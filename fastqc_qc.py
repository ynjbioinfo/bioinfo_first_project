"""
FastQC Quality Control Module

This module provides functions to parse and analyze FastQC output files,
extracting quality metrics and generating QC reports for FASTQ sequencing data.
"""

import json
import os
import re
from typing import Dict, List, Tuple, Optional
from pathlib import Path


class FastQCParser:
    """Parser for FastQC output files and data extraction."""
    
    def __init__(self, fastqc_dir: str):
        """
        Initialize FastQC parser with a directory containing FastQC results.
        
        Args:
            fastqc_dir: Path to FastQC output directory
        """
        self.fastqc_dir = Path(fastqc_dir)
        self.summary_data = {}
        self.detailed_data = {}
    
    def parse_summary(self, summary_file: str) -> Dict:
        """
        Parse FastQC summary.txt file.
        
        Args:
            summary_file: Path to summary.txt file
            
        Returns:
            Dictionary with quality control results
        """
        results = {}
        if not os.path.exists(summary_file):
            raise FileNotFoundError(f"Summary file not found: {summary_file}")
        
        with open(summary_file, 'r') as f:
            for line in f:
                line = line.strip()
                if line:
                    parts = line.split('\t')
                    if len(parts) >= 2:
                        status = parts[0]
                        module = parts[1]
                        results[module] = status
        
        self.summary_data = results
        return results
    
    def parse_data_file(self, data_file: str) -> Dict:
        """
        Parse FastQC data file.
        
        Args:
            data_file: Path to fastqc_data.txt file
            
        Returns:
            Dictionary with parsed data
        """
        data = {}
        current_module = None
        module_data = []
        
        if not os.path.exists(data_file):
            raise FileNotFoundError(f"Data file not found: {data_file}")
        
        with open(data_file, 'r') as f:
            for line in f:
                line = line.rstrip('\n')
                
                if line.startswith('>>'):
                    if current_module and module_data:
                        data[current_module] = module_data
                    current_module = line[2:].split('\t')[0]
                    module_data = []
                elif line.startswith('>>END_MODULE'):
                    if current_module and module_data:
                        data[current_module] = module_data
                    current_module = None
                    module_data = []
                elif current_module and line and not line.startswith('#'):
                    module_data.append(line)
        
        self.detailed_data = data
        return data
    
    def get_quality_scores(self) -> Optional[Dict]:
        """
        Extract quality score information from detailed data.
        
        Returns:
            Dictionary with quality score statistics
        """
        if 'Per base sequence quality' not in self.detailed_data:
            return None
        
        quality_data = {}
        for line in self.detailed_data['Per base sequence quality']:
            if not line.startswith('#'):
                parts = line.split('\t')
                if len(parts) >= 3:
                    base_pos = parts[0]
                    mean_qual = float(parts[1])
                    median_qual = float(parts[2])
                    quality_data[base_pos] = {
                        'mean': mean_qual,
                        'median': median_qual
                    }
        
        return quality_data
    
    def get_gc_content(self) -> Optional[float]:
        """
        Extract GC content from detailed data.
        
        Returns:
            GC content percentage or None if not found
        """
        if 'Sequence composition' not in self.detailed_data:
            return None
        
        gc_pattern = r'GC content: ([\d.]+)%'
        for line in self.detailed_data['Sequence composition']:
            match = re.search(gc_pattern, line)
            if match:
                return float(match.group(1))
        
        return None


class QCValidator:
    """Validator for QC metrics against predefined thresholds."""
    
    # Default quality thresholds
    DEFAULT_THRESHOLDS = {
        'min_mean_quality': 25.0,
        'min_median_quality': 28.0,
        'min_gc_content': 20.0,
        'max_gc_content': 80.0,
        'max_ns': 5.0,
        'adapter_threshold': 1.0
    }
    
    def __init__(self, thresholds: Optional[Dict] = None):
        """
        Initialize QC validator.
        
        Args:
            thresholds: Custom quality thresholds (uses defaults if not provided)
        """
        self.thresholds = self.DEFAULT_THRESHOLDS.copy()
        if thresholds:
            self.thresholds.update(thresholds)
    
    def validate_quality_scores(self, quality_data: Dict) -> Tuple[bool, List[str]]:
        """
        Validate quality scores against thresholds.
        
        Args:
            quality_data: Dictionary of quality scores by position
            
        Returns:
            Tuple of (passed: bool, issues: List[str])
        """
        issues = []
        
        if not quality_data:
            return False, ["No quality data available"]
        
        for pos, scores in quality_data.items():
            if scores['mean'] < self.thresholds['min_mean_quality']:
                issues.append(
                    f"Position {pos}: Mean quality {scores['mean']:.2f} "
                    f"below threshold {self.thresholds['min_mean_quality']}"
                )
            if scores['median'] < self.thresholds['min_median_quality']:
                issues.append(
                    f"Position {pos}: Median quality {scores['median']:.2f} "
                    f"below threshold {self.thresholds['min_median_quality']}"
                )
        
        return len(issues) == 0, issues
    
    def validate_gc_content(self, gc_content: float) -> Tuple[bool, str]:
        """
        Validate GC content against thresholds.
        
        Args:
            gc_content: GC content percentage
            
        Returns:
            Tuple of (passed: bool, message: str)
        """
        if gc_content < self.thresholds['min_gc_content']:
            msg = (f"GC content {gc_content:.2f}% below minimum "
                   f"{self.thresholds['min_gc_content']}")
            return False, msg
        if gc_content > self.thresholds['max_gc_content']:
            msg = (f"GC content {gc_content:.2f}% above maximum "
                   f"{self.thresholds['max_gc_content']}")
            return False, msg
        
        return True, f"GC content {gc_content:.2f}% is acceptable"
    
    def validate_fastqc_status(self, summary_data: Dict) -> Tuple[bool, Dict]:
        """
        Validate overall FastQC status.
        
        Args:
            summary_data: Dictionary from FastQC summary.txt
            
        Returns:
            Tuple of (passed: bool, detailed_results: Dict)
        """
        results = {}
        passed = True
        
        for module, status in summary_data.items():
            if status == 'FAIL':
                results[module] = {'status': status, 'passed': False}
                passed = False
            elif status == 'WARN':
                results[module] = {'status': status, 'passed': True}
            else:
                results[module] = {'status': status, 'passed': True}
        
        return passed, results


def generate_qc_report(fastqc_dir: str, thresholds: Optional[Dict] = None) -> Dict:
    """
    Generate a comprehensive QC report for FastQC output.
    
    Args:
        fastqc_dir: Path to FastQC output directory
        thresholds: Custom quality thresholds
        
    Returns:
        Dictionary containing QC report results
    """
    report = {
        'status': 'PASS',
        'summary': {},
        'quality_analysis': {},
        'gc_analysis': {},
        'issues': []
    }
    
    try:
        # Initialize parser and validator
        parser = FastQCParser(fastqc_dir)
        validator = QCValidator(thresholds)
        
        # Find and parse files
        fastqc_path = Path(fastqc_dir)
        summary_file = fastqc_path / 'summary.txt'
        data_file = fastqc_path / 'fastqc_data.txt'
        
        if summary_file.exists():
            summary_data = parser.parse_summary(str(summary_file))
            passed, results = validator.validate_fastqc_status(summary_data)
            report['summary'] = results
            if not passed:
                report['status'] = 'FAIL'
        
        if data_file.exists():
            parser.parse_data_file(str(data_file))
            
            # Analyze quality scores
            quality_data = parser.get_quality_scores()
            if quality_data:
                q_passed, q_issues = validator.validate_quality_scores(quality_data)
                report['quality_analysis'] = {
                    'status': 'PASS' if q_passed else 'FAIL',
                    'issues': q_issues
                }
                if not q_passed:
                    report['status'] = 'FAIL'
                    report['issues'].extend(q_issues)
            
            # Analyze GC content
            gc_content = parser.get_gc_content()
            if gc_content is not None:
                gc_passed, gc_msg = validator.validate_gc_content(gc_content)
                report['gc_analysis'] = {
                    'gc_content': gc_content,
                    'status': 'PASS' if gc_passed else 'FAIL',
                    'message': gc_msg
                }
                if not gc_passed:
                    report['status'] = 'FAIL'
                    report['issues'].append(gc_msg)
    
    except Exception as e:
        report['status'] = 'ERROR'
        report['error'] = str(e)
    
    return report


def batch_qc_analysis(fastqc_dirs: List[str], thresholds: Optional[Dict] = None) -> Dict[str, Dict]:
    """
    Perform QC analysis on multiple FastQC output directories.
    
    Args:
        fastqc_dirs: List of paths to FastQC output directories
        thresholds: Custom quality thresholds
        
    Returns:
        Dictionary with QC reports for each sample
    """
    batch_results = {}
    
    for fastqc_dir in fastqc_dirs:
        sample_name = Path(fastqc_dir).name
        batch_results[sample_name] = generate_qc_report(fastqc_dir, thresholds)
    
    return batch_results


if __name__ == '__main__':
    # Example usage
    example_fastqc_dir = './fastqc_results'
    
    # Generate QC report for a single sample
    report = generate_qc_report(example_fastqc_dir)
    print("QC Report:")
    print(json.dumps(report, indent=2))
