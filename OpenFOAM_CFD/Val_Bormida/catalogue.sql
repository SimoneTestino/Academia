PRAGMA foreign_keys = ON;
CREATE TABLE provider (
    id TEXT PRIMARY KEY, title TEXT NOT NULL, endpoint TEXT NOT NULL,
    licence TEXT, time_convention TEXT NOT NULL
);
CREATE TABLE station (
    provider_id TEXT REFERENCES provider(id), code TEXT, name TEXT NOT NULL,
    longitude REAL, latitude REAL, PRIMARY KEY (provider_id, code)
);
CREATE TABLE wind (
    provider_id TEXT, code TEXT, reported_time TEXT, speed_m_s REAL CHECK(speed_m_s >= 0),
    from_deg REAL CHECK(from_deg BETWEEN 0 AND 360), status TEXT,
    PRIMARY KEY (provider_id, code, reported_time),
    FOREIGN KEY (provider_id, code) REFERENCES station(provider_id, code)
);
CREATE VIEW station_coverage AS
    SELECT provider_id, code, COUNT(*) AS rows_returned, COUNT(speed_m_s) AS speed_present,
           COUNT(from_deg) AS bearing_present,
           SUM(CASE WHEN speed_m_s = 0 AND from_deg IS NULL THEN 1 ELSE 0 END) AS calm_without_bearing
    FROM wind GROUP BY provider_id, code;
