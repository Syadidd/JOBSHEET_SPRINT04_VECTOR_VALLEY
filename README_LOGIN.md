# Panduan Login dan Uji Coba Vector Valley

Dokumen ini menjelaskan login pada Vector Valley Sprint 04, cara menjalankan aplikasi secara lokal, dan akun uji yang digunakan.

## Alur login

1. Buka aplikasi dan isi nama pengguna serta kata sandi.
2. Pada login pertama, server membuat akun untuk nama pengguna yang belum terdaftar. Kata sandi yang dimasukkan saat itu menjadi kata sandi akun.
3. Pada login berikutnya, masukkan kata sandi yang sama. Kata sandi yang keliru akan ditolak; akun yang sudah ada tidak dibuat ulang.
4. Setelah berhasil, aplikasi memuat progres permainan dan log pertarungan akun tersebut. Progres tersimpan di database lokal agar tetap ada setelah server dimulai ulang.
5. Login membuat sesi dengan masa berlaku delapan jam. Jika sesi kedaluwarsa, muat ulang halaman dan login kembali.

## Menjalankan aplikasi

Pastikan Rust/Cargo, perangkat build C/C++ yang sesuai platform, dan `wasm-pack` sudah tersedia. Jalankan perintah berikut dari folder utama proyek:

```sh
rustup target add wasm32-unknown-unknown
cd game_wasm
cargo test --locked
wasm-pack build --target web --out-dir ../public/pkg
cd ../server
cargo run --locked
```

Server melayani aplikasi di <http://localhost:43106/>. Biarkan terminal server tetap berjalan saat menggunakan aplikasi. Hentikan server dengan `Ctrl+C`.

Untuk memakai port lain, atur variabel lingkungan `VECTOR_VALLEY_PORT` sebelum menjalankan `cargo run --locked`. Contoh PowerShell:

```powershell
$env:VECTOR_VALLEY_PORT = "43107"
cargo run --locked
```

Database SQLite dibuat otomatis di `server/game.db`; migrasi skema juga dijalankan saat server mulai. Akun dan progres uji tersimpan di database ini. Jangan hapus database jika ingin mempertahankan progres.

## Akun uji coba

| Kolom | Nilai |
| --- | --- |
| Nama pengguna (USN) | `251524124` |
| Kata sandi | Tentukan sendiri saat login pertama; kata sandi tidak ditetapkan di konfigurasi proyek |

Jika USN tersebut belum ada di database, masukkan kata sandi pilihan Anda untuk mendaftarkan akun. Catat dan gunakan kembali kata sandi yang sama untuk login berikutnya. Jika akun sudah pernah dibuat, gunakan kata sandi yang sebelumnya dipilih; login tidak dapat mengganti atau memulihkan kata sandi.
