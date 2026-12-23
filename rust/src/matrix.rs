use std::ops::{Index, IndexMut};

/// A dense matrix stored by columns.
#[derive(Clone, Debug, PartialEq)]
pub struct Matrix<T> {
    rows: usize,
    cols: usize,
    data: Vec<T>,
}

impl<T: Copy> Matrix<T> {
    /// From its elements by columns.  Panics if they are not `rows * cols`.
    pub fn from_columns(rows: usize, cols: usize, data: Vec<T>) -> Self {
        assert_eq!(Some(data.len()), rows.checked_mul(cols), "a {rows} x {cols} matrix needs another number of elements");
        Matrix { rows, cols, data }
    }
    /// From its rows.  Panics if they have different lengths.
    pub fn from_rows<R: AsRef<[T]>>(rows: &[R]) -> Self {
        let cols = rows.first().map_or(0, |r| r.as_ref().len());
        assert!(rows.iter().all(|r| r.as_ref().len() == cols), "the rows have different lengths");
        Self::from_fn(rows.len(), cols, |i, j| rows[i].as_ref()[j])
    }
    /// Element (i, j), counted from 0, is `f(i, j)`.
    pub fn from_fn(rows: usize, cols: usize, mut f: impl FnMut(usize, usize) -> T) -> Self {
        let mut data = Vec::with_capacity(rows * cols);
        for j in 0..cols {
            for i in 0..rows {
                data.push(f(i, j));
            }
        }
        Matrix { rows, cols, data }
    }
    /// Number of rows.
    pub fn rows(&self) -> usize {
        self.rows
    }
    /// Number of columns.
    pub fn cols(&self) -> usize {
        self.cols
    }
    /// The elements by columns.
    pub fn as_slice(&self) -> &[T] {
        &self.data
    }
    /// The elements by columns.
    pub fn into_vec(self) -> Vec<T> {
        self.data
    }
    /// Column j.
    pub fn column(&self, j: usize) -> &[T] {
        &self.data[j * self.rows..(j + 1) * self.rows]
    }
    pub(crate) fn ld(&self) -> i64 {
        self.rows.max(1) as i64
    }
}
impl<T> Index<(usize, usize)> for Matrix<T> {
    type Output = T;
    fn index(&self, (i, j): (usize, usize)) -> &T {
        assert!(i < self.rows, "row {i} of {}", self.rows);
        &self.data[i + j * self.rows]
    }
}
impl<T> IndexMut<(usize, usize)> for Matrix<T> {
    fn index_mut(&mut self, (i, j): (usize, usize)) -> &mut T {
        assert!(i < self.rows, "row {i} of {}", self.rows);
        &mut self.data[i + j * self.rows]
    }
}
