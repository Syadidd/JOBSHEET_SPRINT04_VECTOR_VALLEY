pub const EPS: f64 = 1e-6;

#[derive(Clone, Debug, PartialEq)]
pub struct Matrix {
    pub rows: usize,
    pub cols: usize,
    pub data: Vec<f64>,
}
#[derive(Clone, Debug, PartialEq)]
pub enum NonHomogenSolution {
    Unique(Vec<f64>),
    Infinite,
    Inconsistent,
}
#[derive(Clone, Debug, PartialEq)]
pub enum HomogenSolution {
    TrivialOnly,
    NonTrivial(Vec<f64>),
}

impl Matrix {
    pub fn new(rows: usize, cols: usize, data: Vec<f64>) -> Self {
        assert_eq!(rows.checked_mul(cols), Some(data.len()));
        Self { rows, cols, data }
    }
    pub fn get(&self, row: usize, col: usize) -> f64 {
        assert!(row < self.rows && col < self.cols);
        self.data[row * self.cols + col]
    }
    pub fn set(&mut self, row: usize, col: usize, value: f64) {
        assert!(row < self.rows && col < self.cols);
        self.data[row * self.cols + col] = value;
    }
    pub fn multiply(&self, _rhs: &Matrix) -> Option<Matrix> {
        todo!("Periksa dimensi dan hitung hasil perkalian matriks.")
    }
    pub fn transpose(&self) -> Matrix {
        todo!("Tukarkan baris dengan kolom.")
    }
    pub fn det_obe(&self) -> Option<f64> {
        todo!("Gunakan OBE dan perhitungkan pertukaran baris.")
    }
    pub fn inverse_gauss_jordan(&self) -> Option<Matrix> {
        todo!("Gunakan eliminasi Gauss-Jordan. Periksa singularitas.")
    }
    pub fn rank_and_nullity(&self) -> (usize, usize) {
        todo!("Tentukan rank dan dimensi kernel.")
    }
}

pub fn solve_spl_non_homogen(_a: &Matrix, _b: &[f64]) -> NonHomogenSolution {
    todo!("Bedakan solusi unik, tak hingga, dan sistem tidak konsisten.")
}
pub fn solve_spl_homogen(_a: &Matrix) -> HomogenSolution {
    todo!("Jika ada variabel bebas, kembalikan satu vektor kernel bukan nol.")
}

fn p2_rref(data: &mut [f64], rows: usize, cols: usize, pivot_cols: usize) -> Vec<usize> {
    let mut pivots = Vec::new();
    let mut r = 0;
    for c in 0..pivot_cols {
        if r >= rows {
            break;
        }
        
        let mut best = r;
        for i in (r + 1)..rows {
            if data[i * cols + c].abs() > data[best * cols + c].abs() {
                best = i;
            }
        }
        if data[best * cols + c].abs() <= EPS {
            continue; 
        }
        if best != r {
            for j in 0..cols {
                data.swap(best * cols + j, r * cols + j);
            }
        }
        let p = data[r * cols + c];
        for j in 0..cols {
            data[r * cols + j] /= p;
        }
        for i in 0..rows {
            if i != r {
                let f = data[i * cols + c];
                if f != 0.0 {
                    for j in 0..cols {
                        data[i * cols + j] -= f * data[r * cols + j];
                    }
                }
            }
        }
        pivots.push(c);
        r += 1;
    }
    pivots
}

pub fn solve_spl_non_homogen(a: &Matrix, b: &[f64]) -> NonHomogenSolution {
    assert_eq!(b.len(), a.rows, "b must have one entry per row of A");
    let n = a.cols;
    let w = n + 1; 
    let mut aug = vec![0.0; a.rows * w];
    for i in 0..a.rows {
        for j in 0..n {
            aug[i * w + j] = a.get(i, j);
        }
        aug[i * w + n] = b[i];
    }
    let pivots = p2_rref(&mut aug, a.rows, w, n);
    if (pivots.len()..a.rows).any(|i| aug[i * w + n].abs() > EPS) {
        return NonHomogenSolution::Inconsistent;
    }
    if pivots.len() < n {
        return NonHomogenSolution::Infinite;
    }
    NonHomogenSolution::Unique((0..n).map(|k| aug[k * w + n]).collect())
}

pub fn solve_spl_homogen(a: &Matrix) -> HomogenSolution {
    let mut r = a.data.clone();
    let pivots = p2_rref(&mut r, a.rows, a.cols, a.cols);
    let Some(free) = (0..a.cols).find(|c| !pivots.contains(c)) else {
        return HomogenSolution::TrivialOnly; 
    };
    let mut v = vec![0.0; a.cols];
    v[free] = 1.0;
    for (i, &p) in pivots.iter().enumerate() {
        v[p] = -r[i * a.cols + free];
    }
    HomogenSolution::NonTrivial(v)
}

pub fn cross_product_3d(_a: [f64; 3], _b: [f64; 3]) -> [f64; 3] {
    todo!("Hitung hasil kali silang dengan kaidah tangan kanan.")
}

#[cfg(test)]
mod tests;
