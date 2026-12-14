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
    pub fn multiply(&self, rhs: &Matrix) -> Option<Matrix> {
        // A (m x n) hanya bisa dikalikan B (n x p); hasilnya m x p.
        if self.cols != rhs.rows {
            return None;
        }
        let mut result = Matrix::new(self.rows, rhs.cols, vec![0.0; self.rows * rhs.cols]);
        for i in 0..self.rows {
            for j in 0..rhs.cols {
                let mut sum = 0.0;
                for k in 0..self.cols {
                    sum += self.get(i, k) * rhs.get(k, j);
                }
                result.set(i, j, sum);
            }
        }
        Some(result)
    }
    pub fn transpose(&self) -> Matrix {
        // Elemen (i, j) pada matriks asal menjadi elemen (j, i).
        let mut result = Matrix::new(self.cols, self.rows, vec![0.0; self.data.len()]);
        for i in 0..self.rows {
            for j in 0..self.cols {
                result.set(j, i, self.get(i, j));
            }
        }
        result
    }
    pub fn det_obe(&self) -> Option<f64> {
        // Determinan hanya ada untuk matriks persegi.
        if self.rows != self.cols {
            return None;
        }
        let n = self.rows;
        let mut a = self.clone();
        let mut det = 1.0;
        for col in 0..n {
            // Pivot parsial: pilih baris dengan nilai mutlak terbesar pada kolom ini.
            let mut pivot = col;
            for row in (col + 1)..n {
                if a.get(row, col).abs() > a.get(pivot, col).abs() {
                    pivot = row;
                }
            }
            if a.get(pivot, col).abs() < EPS {
                return Some(0.0); // kolom tanpa pivot: matriks singular
            }
            if pivot != col {
                // Setiap pertukaran baris membalik tanda determinan.
                for j in 0..n {
                    let tmp = a.get(col, j);
                    a.set(col, j, a.get(pivot, j));
                    a.set(pivot, j, tmp);
                }
                det = -det;
            }
            let pivot_value = a.get(col, col);
            det *= pivot_value;
            // Menambah kelipatan baris pivot ke baris di bawahnya tidak mengubah determinan.
            for row in (col + 1)..n {
                let factor = a.get(row, col) / pivot_value;
                for j in col..n {
                    let value = a.get(row, j) - factor * a.get(col, j);
                    a.set(row, j, value);
                }
            }
        }
        Some(det)
    }
    pub fn inverse_gauss_jordan(&self) -> Option<Matrix> {
        // Invers hanya ada untuk matriks persegi.
        if self.rows != self.cols {
            return None;
        }
        let n = self.rows;
        let mut a = self.clone();
        let mut inv = Matrix::new(n, n, vec![0.0; n * n]);
        for i in 0..n {
            inv.set(i, i, 1.0); // mulai dari matriks identitas
        }
        for col in 0..n {
            let mut pivot = col;
            for row in (col + 1)..n {
                if a.get(row, col).abs() > a.get(pivot, col).abs() {
                    pivot = row;
                }
            }
            if a.get(pivot, col).abs() < EPS {
                return None; // singular: tidak punya invers
            }
            if pivot != col {
                for j in 0..n {
                    let tmp = a.get(col, j);
                    a.set(col, j, a.get(pivot, j));
                    a.set(pivot, j, tmp);
                    let tmp = inv.get(col, j);
                    inv.set(col, j, inv.get(pivot, j));
                    inv.set(pivot, j, tmp);
                }
            }
            // Jadikan pivot bernilai 1.
            let pivot_value = a.get(col, col);
            for j in 0..n {
                a.set(col, j, a.get(col, j) / pivot_value);
                inv.set(col, j, inv.get(col, j) / pivot_value);
            }
            // Nolkan kolom ini pada semua baris lain (di atas dan di bawah).
            for row in 0..n {
                if row == col {
                    continue;
                }
                let factor = a.get(row, col);
                if factor == 0.0 {
                    continue;
                }
                for j in 0..n {
                    a.set(row, j, a.get(row, j) - factor * a.get(col, j));
                    inv.set(row, j, inv.get(row, j) - factor * inv.get(col, j));
                }
            }
        }
        Some(inv)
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
pub fn cross_product_3d(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    // Kaidah tangan kanan: determinan simbolik dengan vektor satuan i, j, k.
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[cfg(test)]
mod tests;
